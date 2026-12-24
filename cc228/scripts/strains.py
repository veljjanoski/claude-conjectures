"""Find the copy of a repeat locus in another genome of the same species.

A locus is a repeat with the 150 letters before it (L) and after it (R), taken
from the reference genome. Its copy in another genome is the place where L and
R are found again, on either strand, with whatever lies between them:

    ...[ L, 150 letters ][ the repeat, any length ][ R, 150 letters ]...

L and R are located by exact 20-letter seeds (four from each) and then compared
letter by letter without gaps, so a copy whose flank carries an insertion or
deletion is not found.
"""
import ssr

FLANK = 150
SEED = 20
SEED_OFFSETS = (0, 35, 75, 120)       # distance of each seed from the repeat-side end of the flank
MAX_TRACT = 1500
MAX_MISMATCH = 30                     # per copy against the reference flanks (10%)


def hamming(a, b):
    return sum(1 for x, y in zip(a, b) if x != y or x == "N")


def _all(text, word):
    out, i = [], text.find(word)
    while i != -1:
        out.append(i)
        i = text.find(word, i + 1)
    return out


def is_pure(tract, period):
    return all(tract[i] == tract[i + period] for i in range(len(tract) - period)) and "N" not in tract


def find_copy(contigs, left, right, period, unit_class):
    """Best copy of the locus in `contigs` (list of (name, seq)).

    Returns None, or a dict with contig, strand, start, end (of the stretch
    between the flanks, on the strand read), tract, left and right (the copy's
    own flanks), mismatches against the reference flanks, pure (the stretch is
    an exact repeat of the reference's unit class and period) and candidates
    (number of placements within the mismatch limit; above 1 = ambiguous)."""
    if len(left) != FLANK or len(right) != FLANK or "N" in left or "N" in right:
        return None
    best, n_ok = None, 0
    for name, seq in contigs:
        for strand in "+-":
            s = seq if strand == "+" else ssr.revcomp(seq)
            starts, ends = set(), set()
            for off in SEED_OFFSETS:
                word = left[FLANK - off - SEED:FLANK - off]
                for i in _all(s, word):
                    starts.add(i + SEED + off)
                word = right[off:off + SEED]
                for i in _all(s, word):
                    ends.add(i - off)
            for a in sorted(starts):
                if a < FLANK:
                    continue
                for b in sorted(ends):
                    if not 0 <= b - a <= MAX_TRACT or b + FLANK > len(s):
                        continue
                    lf, rf = s[a - FLANK:a], s[b:b + FLANK]
                    mm = hamming(left, lf) + hamming(right, rf)
                    if mm > MAX_MISMATCH:
                        continue
                    n_ok += 1
                    if best is None or mm < best["mismatches"]:
                        tract = s[a:b]
                        pure = len(tract) >= period and is_pure(tract, period) and \
                            ssr.canonical(tract[:period])[0] == unit_class
                        best = dict(contig=name, strand=strand, start=a, end=b, tract=tract,
                                    left=lf, right=rf, mismatches=mm, pure=pure)
    if best is not None:
        best["candidates"] = n_ok
    return best


def pair_class(copy_a, copy_b):
    """(flank mismatches between two copies, lengths differ?)"""
    mm = hamming(copy_a["left"], copy_b["left"]) + hamming(copy_a["right"], copy_b["right"])
    return mm, len(copy_a["tract"]) != len(copy_b["tract"])
