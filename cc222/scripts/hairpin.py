"""Find hairpins (perfect inverted repeats) in DNA.

A hairpin here is a stretch of DNA whose two ends can pair with each other:

    5'-  a ......stem...... [ loop ] ......stem...... b  -3'

Position a+k pairs with position b-k for k = 0 .. stem-1, by the Watson-Crick
rule only (A with T, C with G). The stem is the longest run of such pairs
counted from the outside in, with no mismatch and no bulge. The loop is what
is left in the middle and must have at least MIN_LOOP letters.

Each hairpin is reported once, by its outermost pair, as

    (a, b, stem, gc)

with a and b 0-based inclusive positions, stem the number of pairs and gc the
number of those pairs that are G-C or C-G. Letters other than ACGT pair with
nothing.
"""
import gzip

import numpy as np

MIN_LOOP = 3
K = 9                     # seed length; no stem shorter than this is found

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i
    _CODE[ord(_c.lower())] = _i


def encode(seq):
    """ACGT -> 0..3, anything else -> 4."""
    return _CODE[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]


def read_fasta(path):
    """Yield (name, sequence in upper case) from a FASTA file, gzipped or not."""
    opener = gzip.open if str(path).endswith(".gz") else open
    name, parts = None, []
    with opener(path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts).upper()


_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


def find_hairpins(seq, min_stem=9, max_span=60, min_loop=MIN_LOOP):
    """All hairpins with a stem of at least min_stem pairs whose two arms and
    loop together span at most max_span letters. Sorted by (a, b)."""
    if min_stem < K:
        raise ValueError(f"min_stem must be at least {K}")
    n = len(seq)
    if n < 2 * K + min_loop:
        return []
    x = encode(seq).astype(np.int64)
    bad = (x == 4)
    xs = np.where(bad, 0, x)
    m = n - K + 1
    fwd = np.zeros(m, dtype=np.int64)       # the K letters starting at i, as a number
    rc = np.zeros(m, dtype=np.int64)        # their reverse complement, as a number
    nbad = np.zeros(m, dtype=np.int64)
    for k in range(K):
        fwd = fwd * 4 + xs[k:k + m]
        rc = rc + (3 - xs[k:k + m]) * (4 ** k)
        nbad += bad[k:k + m]
    fwd[nbad > 0] = -1                      # a window with a non-ACGT letter matches nothing
    rc[nbad > 0] = -2

    seeds = set()
    # left arm starts at i, right arm starts at j = i + d
    for d in range(K + min_loop, min(max_span - K, m - 1) + 1):
        hit = np.nonzero(fwd[:m - d] == rc[d:])[0]
        for i in hit.tolist():
            seeds.add((i, i + d + K - 1))   # outer pair of this seed: (i, j + K - 1)

    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    found = {}
    for a, b in seeds:
        # slide outward to the outermost pair of the same stem
        while a > 0 and b < n - 1 and comp.get(seq[a - 1]) == seq[b + 1]:
            a, b = a - 1, b + 1
        if (a, b) in found:
            continue
        stem = 0
        while a + stem < b - stem and comp.get(seq[a + stem]) == seq[b - stem]:
            stem += 1
        span = b - a + 1
        stem = min(stem, (span - min_loop) // 2)
        found[(a, b)] = stem
    out = []
    for (a, b), stem in found.items():
        if stem < min_stem:
            continue
        if b - a + 1 > max_span:
            # the outward slide made it too long: keep the innermost part that fits
            trim = -(-(b - a + 1 - max_span) // 2)
            a, b, stem = a + trim, b - trim, stem - trim
            if stem < min_stem:
                continue
        gc = sum(1 for k in range(stem) if seq[a + k] in "GC")
        out.append((a, b, stem, gc))
    return sorted(set(out))
