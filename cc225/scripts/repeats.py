"""Repeat mapper and array caller for the re-run of Claude Conjecture #225.

The page gives five 16-letter repeat sequences (three "marine", two
"Chryseobacterium"), a mapping rule (at most two mismatches, followed by AT)
and an array rule (same-strand repeats up to 4 kb apart, three or more).
Everything the page leaves open is a named option here, so the alternative
readings can be counted side by side.

Coordinates are 0-based. A site's footprint is the 18 letters (16 + 2) on the
forward strand, [start, start + 18), whichever strand the repeat reads on.
"""
import numpy as np

MARINE = ("AAAGTTCAAATAAACG", "AAAGTTCAAATAAAGG", "AAAGTTCAATAAAACG")
CHRYSEO = ("AAAATCTCAAAAAACG", "ATAATCTCAAAAAACG")
VARIANTS = MARINE + CHRYSEO                  # index 0-2 marine, 3-4 Chryseobacterium
CLASS_OF = ("marine",) * 3 + ("chryseo",) * 2
REPEAT_LEN = 16
FOOT = 18                                    # 16 letters + the two that follow

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i
    _CODE[ord(_c.lower())] = _i
_COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def encode(seq):
    """str or bytes -> uint8 codes (A0 C1 G2 T3, anything else 4)."""
    if isinstance(seq, str):
        seq = seq.encode("ascii")
    return _CODE[np.frombuffer(seq, dtype=np.uint8)]


def _mismatches(codes, pattern, offset, n_pos):
    """Mismatch count of `pattern` at forward positions offset .. offset + n_pos - 1."""
    mm = np.zeros(n_pos, dtype=np.uint8)
    for j, ch in enumerate(pattern):
        mm += codes[offset + j: offset + j + n_pos] != _CODE[ord(ch)]
    return mm


def raw_sites(seq, max_mm=3, variants=VARIANTS):
    """Every place where one of the 16-letter sequences matches with at most
    `max_mm` mismatches (no gaps), on either strand, with room for the two
    letters after it.

    Returns a list of (start, strand, variant_index, mismatches, tail), one
    entry per (start, strand): the variant with the fewest mismatches, ties to
    the lower index. `tail` is the two letters after the 16, read on the
    repeat's own strand. A letter other than A, C, G, T never matches.
    """
    codes = encode(seq)
    n_pos = len(codes) - FOOT + 1
    if n_pos <= 0:
        return []
    if isinstance(seq, bytes):
        seq = seq.decode("ascii")
    out = []
    for strand in "+-":
        best = np.full(n_pos, 255, dtype=np.uint8)
        which = np.zeros(n_pos, dtype=np.uint8)
        for vi, v in enumerate(variants):
            if strand == "+":
                mm = _mismatches(codes, v, 0, n_pos)          # 16 letters, then the tail
            else:
                mm = _mismatches(codes, revcomp(v), 2, n_pos)  # tail first, then the 16
            better = mm < best
            best[better] = mm[better]
            which[better] = vi
        for p in np.flatnonzero(best <= max_mm):
            p = int(p)
            if strand == "+":
                tail = seq[p + 16: p + 18].upper()
            else:
                tail = revcomp(seq[p: p + 2]).upper()
            out.append((p, strand, int(which[p]), int(best[p]), tail))
    out.sort()
    return out


def call_sites(raw, max_mm=2, need_at=True, classes=("marine", "chryseo")):
    """Apply the mapping rule to raw_sites() output for ONE contig.

    Keeps sites with at most `max_mm` mismatches, followed by AT when
    `need_at`, of the wanted variant classes. No two kept sites share a
    letter: where footprints overlap (either strand), the one with fewer
    mismatches is kept, ties to the lower start, then to the '+' strand.
    Returns (kept sites sorted by start, number dropped for overlap).
    """
    cand = [s for s in raw
            if s[3] <= max_mm and (s[4] == "AT" or not need_at) and CLASS_OF[s[2]] in classes]
    cand.sort(key=lambda s: (s[3], s[0], s[1] != "+"))
    kept = []
    taken = []                                     # starts of kept footprints
    for s in cand:
        if any(abs(s[0] - t) < FOOT for t in taken):
            continue
        kept.append(s)
        taken.append(s[0])
    kept.sort()
    return kept, len(cand) - len(kept)


def call_arrays(sites, max_dist=4000, min_n=3, measure="start", same_class=False):
    """Join the sites of ONE contig into arrays.

    Sites on the same strand are chained while the next one is at most
    `max_dist` letters away; a chain of at least `min_n` sites is an array.
    measure="start": distance from one footprint start to the next start.
    measure="gap":   letters between the two footprints.
    same_class=True also breaks a chain where the variant class changes.
    Sites on the other strand lying in between do not break a chain.
    Returns a list of arrays; each array is the list of its sites in
    reading order of the repeat (ascending start on '+', descending on '-').
    """
    arrays = []
    for strand in "+-":
        chain = []
        for s in sorted(x for x in sites if x[1] == strand):
            if chain:
                prev = chain[-1]
                d = s[0] - prev[0] if measure == "start" else s[0] - (prev[0] + FOOT)
                if d > max_dist or (same_class and CLASS_OF[s[2]] != CLASS_OF[prev[2]]):
                    if len(chain) >= min_n:
                        arrays.append(chain)
                    chain = []
            chain.append(s)
        if len(chain) >= min_n:
            arrays.append(chain)
    return [a if a[0][1] == "+" else a[::-1] for a in arrays]


def hamming_hits(window, pattern, max_mm):
    """Positions in `window` (str) where `pattern` matches with <= max_mm
    mismatches, as a list of (position, mismatches). Plain Python, for the
    short windows of the half-site test."""
    window = window.upper()
    hits = []
    L = len(pattern)
    for i in range(len(window) - L + 1):
        mm = 0
        for a, b in zip(window[i:i + L], pattern):
            if a != b:
                mm += 1
                if mm > max_mm:
                    break
        else:
            hits.append((i, mm))
    return hits
