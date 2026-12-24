"""Simple sequence repeats, the half-site beside them, and shuffled controls.

Definitions used throughout this re-run (the page leaves several of them open;
see the README):

Repeat      A maximal exact run with period p (2 <= p <= 12): every letter
            equals the letter p positions later. The unit is the first p
            letters and must be primitive (not itself a shorter unit repeated),
            so each run is reported once, at its smallest period. A run must be
            at least `min_len` letters long and hold at least two full units.
            N never matches anything.
Class       The alphabetically smallest of all rotations of the unit and of its
            reverse complement. AAG, AGA, GAA, CTT, TCT and TTC are all "AAG".
Orientation "+" when the run, read on the given strand, spells a rotation of
            its class name, "-" when the other strand does, "b" when both do.
Half-site   TTGC or TTGA on the 5' side of the run, read in the run's
            orientation. Its gap is the number of letters between the end of
            the four-letter site and the first letter of the run; a negative
            gap means the site overlaps the start of the run.
"""
import random

import numpy as np

_COMP = str.maketrans("ACGTN", "TGCAN")
HALF_SITES = ("TTGC", "TTGA")
GAP_MIN, GAP_MAX = -3, 8          # range of gaps recorded for every repeat


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


def is_primitive(unit):
    p = len(unit)
    return not any(p % q == 0 and unit == unit[:q] * (p // q) for q in range(1, p))


def canonical(unit):
    """Return (class name, orientation) of a repeat unit."""
    rots = {unit[i:] + unit[:i] for i in range(len(unit))}
    rc = revcomp(unit)
    rc_rots = {rc[i:] + rc[:i] for i in range(len(rc))}
    name = min(rots | rc_rots)
    if name in rots and name in rc_rots:
        return name, "b"
    return name, "+" if name in rots else "-"


def find_repeats(seq, min_len=15, min_unit=2, max_unit=12, min_copies=2):
    """All repeats in `seq` (upper-case str). Returns a list of
    (start, end, period, unit) with 0-based half-open coordinates, sorted."""
    n = len(seq)
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    valid = (arr == 65) | (arr == 67) | (arr == 71) | (arr == 84)
    out = []
    for p in range(min_unit, max_unit + 1):
        if n <= p:
            break
        eq = (arr[:-p] == arr[p:]) & valid[:-p]
        need = max(min_len, min_copies * p) - p        # run of matches needed
        if need < 1:
            need = 1
        d = np.diff(np.concatenate(([0], eq.view(np.int8), [0])))
        starts = np.flatnonzero(d == 1)
        ends = np.flatnonzero(d == -1)
        keep = (ends - starts) >= need
        for s, e in zip(starts[keep].tolist(), ends[keep].tolist()):
            unit = seq[s:s + p]
            if is_primitive(unit):
                out.append((s, e + p, p, unit))
    out.sort()
    return out


def oriented(seq, start, end, orientation, flank=60):
    """The run and its 5' flank, read in the run's orientation.
    Returns (flank5, run). `orientation` "b" is read as "+"."""
    if orientation == "-":
        return revcomp(seq[end:end + flank]), revcomp(seq[start:end])
    return seq[max(0, start - flank):start], seq[start:end]


def half_sites(flank5, run, gap_min=GAP_MIN, gap_max=GAP_MAX):
    """Every TTGC/TTGA whose gap to the run lies in [gap_min, gap_max].
    Returns a list of (gap, site, has_gg); has_gg is True when GG sits ten and
    nine letters before the site (the page's GG-N8-TTG[CA])."""
    s = flank5 + run[:max(0, -gap_min)]
    f = len(flank5)
    found = []
    for gap in range(gap_min, gap_max + 1):
        e = f - gap                       # end of the candidate site in s
        if e - 4 < 0 or e > len(s):
            continue
        site = s[e - 4:e]
        if site in HALF_SITES:
            gg = e - 14 >= 0 and s[e - 14:e - 12] == "GG"
            found.append((gap, site, gg))
    return found


def encode_sites(sites):
    """Compact text form for tables: "0:TTGC:1,-2:TTGA:0" or "." for none."""
    if not sites:
        return "."
    return ",".join(f"{g}:{s}:{int(gg)}" for g, s, gg in sites)


def decode_sites(text):
    if text in (".", ""):
        return []
    out = []
    for part in text.split(","):
        g, s, gg = part.split(":")
        out.append((int(g), s, gg == "1"))
    return out


def has_site(sites, lo=0, hi=3, need_gg=False, which=HALF_SITES):
    return any(lo <= g <= hi and s in which and (gg or not need_gg) for g, s, gg in sites)


# ---------------------------------------------------------------- shuffles

def shuffle_mono(seq, rng):
    letters = list(seq)
    rng.shuffle(letters)
    return "".join(letters)


def shuffle_dinuc(seq, rng):
    """Random sequence with exactly the same letter pairs (and so the same
    first and last letter) as `seq`: the Altschul-Erickson method."""
    n = len(seq)
    if n < 3:
        return seq
    last = seq[-1]
    edges = {}
    for a, b in zip(seq, seq[1:]):
        edges.setdefault(a, []).append(b)
    verts = [v for v in edges if v != last]
    while True:
        # pick, for every letter but the last one, the pair that is used last;
        # together these must lead to the final letter
        final = {v: rng.choice(edges[v]) for v in verts}
        ok = True
        for v in verts:
            seen, x = set(), v
            while x != last:
                if x in seen or x not in final:
                    ok = False
                    break
                seen.add(x)
                x = final[x]
            if not ok:
                break
        if ok:
            break
    order = {}
    for v, nxt in edges.items():
        rest = list(nxt)
        if v in final:
            rest.remove(final[v])
            rng.shuffle(rest)
            rest.append(final[v])
        else:
            rng.shuffle(rest)
        order[v] = rest[::-1]            # pop() from the end = first to use
    out = [seq[0]]
    cur = seq[0]
    for _ in range(n - 1):
        cur = order[cur].pop()
        out.append(cur)
    return "".join(out)


def shuffled_site_rate(flank5, run, n, rng, lo=0, hi=3, kind="dinuc", width=50,
                       need_gg=False):
    """Share of `n` shuffles of the last `width` letters of the 5' flank in
    which a half-site with gap in [lo, hi] appears. The run itself is kept."""
    part = flank5[-width:]
    if "N" in part or len(part) < 8:
        return None
    head = flank5[:-width] if len(flank5) > width else ""
    fn = shuffle_dinuc if kind == "dinuc" else shuffle_mono
    hits = 0
    for _ in range(n):
        f = head + fn(part, rng)
        if has_site(half_sites(f, run, lo, hi), lo, hi, need_gg):
            hits += 1
    return hits / n


# ---------------------------------------------------------- codon shuffle

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AAS[16 * i + 4 * j + k]
               for i, a in enumerate(_BASES) for j, b in enumerate(_BASES)
               for k, c in enumerate(_BASES)}       # translation table 11


def translate(cds):
    return "".join(CODON_TABLE.get(cds[i:i + 3], "X") for i in range(0, len(cds) - 2, 3))


def shuffle_synonymous(cds, keep, rng):
    """Permute codons among positions that encode the same amino acid.
    `cds` is read from its first letter in frame; `keep` is a set of codon
    indices left in place (the first codon is always kept). The protein and
    the gene's codon counts stay the same."""
    codons = [cds[i:i + 3] for i in range(0, len(cds) - len(cds) % 3, 3)]
    tail = cds[len(codons) * 3:]
    groups = {}
    for i, c in enumerate(codons):
        if i == 0 or i in keep or c not in CODON_TABLE:
            continue
        groups.setdefault(CODON_TABLE[c], []).append(i)
    new = list(codons)
    for idx in groups.values():
        pool = [codons[i] for i in idx]
        rng.shuffle(pool)
        for i, c in zip(idx, pool):
            new[i] = c
    return "".join(new) + tail


def make_rng(*seed):
    return random.Random("cc228:" + ":".join(str(s) for s in seed))
