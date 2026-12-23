"""Line up genomes of one species against a reference, without gaps.

The page aligned genomes with minimap2. This re-run uses its own small
aligner instead, so nothing here is shared with the page's tool chain:

1. An ANCHOR is a stretch of K letters that occurs exactly once in the
   reference and exactly once in the other genome (either strand).
2. Anchors are sorted along the reference. Two neighbouring anchors are
   CHAINED when they are at most MAX_GAP bp apart and lie on the same
   diagonal: same contigs, same strand, same offset. Between chained anchors
   the two genomes therefore have the same length, so every letter in
   between can be compared position by position. Where an insertion or
   deletion separates two anchors they are not chained and the DNA between
   them is left uncalled.
3. A stretch between two chained anchors in which more than MAX_GAP_MISMATCH
   of the letters differ is left uncalled (unrelated DNA of equal length).
4. A reference position covered by two different chains is left uncalled.

Result: for every reference position, the letter of the other genome that
lines up with it, or "uncalled".
"""
import numpy as np

K = 21                    # anchor length (odd, so no anchor equals its own reverse complement)
MAX_GAP = 300             # largest distance between two chained anchors (start to start)
MAX_GAP_MISMATCH = 0.30   # stretches between anchors that differ more than this are dropped
MIN_GAP_FOR_FILTER = 10   # ... if they are at least this long


def concat(contigs):
    """Join contigs into one array with a 4 (N) between them; return array and starts."""
    parts, starts, pos = [], [], 0
    for _, c in contigs:
        starts.append(pos)
        parts.append(c)
        parts.append(np.array([4], dtype=np.uint8))
        pos += len(c) + 1
    return np.concatenate(parts), np.array(starts, dtype=np.int64)


def canonical_kmers(codes, k=K):
    """For every start position: the smaller of the k-mer and its reverse complement,
    whether the forward one is the smaller, and whether the window is free of N."""
    n = len(codes) - k + 1
    if n <= 0:
        return (np.zeros(0, np.uint64), np.zeros(0, bool), np.zeros(0, bool))
    c = codes.astype(np.uint64)
    fwd = np.zeros(n, dtype=np.uint64)
    rev = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        fwd |= (c[j: j + n] & np.uint64(3)) << np.uint64(2 * (k - 1 - j))
        rev |= (np.uint64(3) - (c[j: j + n] & np.uint64(3))) << np.uint64(2 * j)
    bad = np.concatenate(([0], np.cumsum(codes > 3)))
    ok = (bad[k:] - bad[:-k]) == 0
    return np.minimum(fwd, rev), fwd < rev, ok


def unique_kmers(codes, k=K):
    """Sorted k-mers that occur exactly once, with position and orientation."""
    can, is_fwd, ok = canonical_kmers(codes, k)
    pos = np.nonzero(ok)[0]
    can = can[pos]
    order = np.argsort(can, kind="stable")
    can, pos = can[order], pos[order]
    single = np.ones(len(can), dtype=bool)
    if len(can) > 1:
        same = can[1:] == can[:-1]
        single[1:] &= ~same
        single[:-1] &= ~same
    return can[single], pos[single], is_fwd[pos[single]]


class Reference:
    def __init__(self, contigs, k=K):
        self.k = k
        self.codes, self.starts = concat(contigs)
        self.names = [n for n, _ in contigs]
        self.kmers, self.pos, self.fwd = unique_kmers(self.codes, k)
        self.contig_of = np.searchsorted(self.starts, np.arange(len(self.codes)), side="right") - 1


def call_bases(ref, contigs, max_gap=MAX_GAP, max_gap_mismatch=MAX_GAP_MISMATCH):
    """Letter of the other genome at every reference position (4 = uncalled)."""
    k = ref.k
    q, qstarts = concat(contigs)
    qk, qpos, qfwd = unique_kmers(q, k)
    _, ir, iq = np.intersect1d(ref.kmers, qk, assume_unique=True, return_indices=True)
    out = np.full(len(ref.codes), 4, dtype=np.uint8)
    if len(ir) < 2:
        return out
    r = ref.pos[ir].astype(np.int64)
    p = qpos[iq].astype(np.int64)
    same = ref.fwd[ir] == qfwd[iq]
    order = np.argsort(r)
    r, p, same = r[order], p[order], same[order]
    # same strand: query position = reference position + key
    # opposite strand: query position = key - reference position
    key = np.where(same, p - r, p + r + k - 1)
    rcontig = ref.contig_of[r]
    qcontig = np.searchsorted(qstarts, p, side="right") - 1
    chained = ((same[1:] == same[:-1]) & (key[1:] == key[:-1]) & (rcontig[1:] == rcontig[:-1])
               & (qcontig[1:] == qcontig[:-1]) & (r[1:] - r[:-1] <= max_gap))
    first = np.concatenate(([True], ~chained))          # anchor starts a chain
    last = np.concatenate((~chained, [True]))           # anchor ends a chain
    starts, ends = r[first], r[last] + k - 1            # inclusive reference intervals
    n = len(ref.codes)
    cover = np.zeros(n + 1, dtype=np.int32)
    np.add.at(cover, starts, 1)
    np.add.at(cover, ends + 1, -1)
    cover = np.cumsum(cover[:-1])
    chain_id = np.full(n, -1, dtype=np.int64)
    chain_id[starts] = np.arange(len(starts))
    chain_id = np.maximum.accumulate(chain_id)
    use = np.nonzero(cover == 1)[0]
    cid = chain_id[use]
    ckey, csame = key[first][cid], same[first][cid]
    qp = np.where(csame, use + ckey, ckey - use)
    b = q[qp]
    b = np.where(csame | (b > 3), b, 3 - b)
    out[use] = b
    # drop stretches between chained anchors that differ too much
    mism = ((out != ref.codes) & (out < 4) & (ref.codes < 4)).astype(np.int64)
    cm = np.concatenate(([0], np.cumsum(mism)))
    gs, ge = r[:-1][chained] + k, r[1:][chained]         # stretch [gs, ge) between two anchors
    length = ge - gs
    bad = (length >= MIN_GAP_FOR_FILTER) & (cm[np.maximum(ge, gs)] - cm[gs] > max_gap_mismatch * length)
    if bad.any():
        drop = np.zeros(n + 1, dtype=np.int32)
        np.add.at(drop, gs[bad], 1)
        np.add.at(drop, ge[bad], -1)
        out[np.cumsum(drop[:-1]) > 0] = 4
    out[ref.codes > 3] = 4
    return out
