"""Where do copies of a cassette start to match? Re-implementation of the
page's third program, from its description:

  "A third program required at least 30 shared 15-nucleotide sequences in
   register with one another 101-300 nucleotides after the AT and no shared
   12-nucleotide sequence 101-300 nucleotides before the repeat. This program
   set no identity condition nearer the repeat and kept one pair, from
   different genomes, per family of matching sequences. It was run on all
   repeats of the marine variant and on those within arrays that had no
   further repeat within 320 nucleotides after the AT. Identity across the
   repeat was scored without gaps."

Reading fixed here:
  anchor      a called repeat (collect.py) with 330 letters on both sides,
              no letter other than A, C, G, T in the two windows
  after       letters 101-300 after the AT; before: letters 101-300 before
              the repeat's first letter
  match       two anchors share at least 30 15-letter words at the same
              offset difference in their "after" windows
  family      anchors connected by matches (single linkage)
  pair        two anchors of one family, from different genomes, that match
              directly and share no 12-letter word (any offsets, same
              strand) in their "before" windows; one pair per family, drawn
              at random (N_DRAWS draws; values are means over draws)
  identity    letters equal at the same distance from the repeat, no gaps;
              reported for the 10 letters before the repeat, the 7 after the
              AT, and position by position
  duplicates  anchors whose 330 + 18 + 330 letters are identical are counted
              once, and the genomes they come from are remembered: two unique
              anchors form a pair "from different genomes" when some genome
              of the one differs from some genome of the other

Controls:
  unrelated   random pairs of anchors from different families and genomes
  mirror      the roles of the two sides swapped: copies that match 101-300
              BEFORE the repeat and share nothing 101-300 after it
  look-alike  the same program anchored at look-alike places that are not
              called repeats (3 mismatches, or not followed by AT), at least
              4,000 letters from any called repeat, as many per genome as
              the genome has unique usable repeats of the class

Writes RESULTS/<tag>_cassette_summary.tsv, _cassette_profile.tsv,
_cassette_pairs.tsv.

Usage:
    python -I cassette_pairs.py DATA_DIR RESULTS_DIR TAG [draws=20]
"""
import csv
import gzip
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

FLANK = 330
WIN = (100, 300)             # letters 101-300 away from the repeat
K_MATCH, MIN_SHARED = 15, 30
K_EXCLUDE = 12
FAR = 4000
BUCKET_CAP = 3000            # a 15-letter word occurring more often than this (over all windows of the
                             # set) proposes no pairs: a shortcut for low-complexity words. Pairs whose
                             # shared words are ALL that common would be missed; the number of skipped
                             # words is printed, and the second program has no such shortcut.
PAIR_BATCH = 2_000_000
PROFILE = 40
N_UNRELATED = 5000
_CODE = np.full(256, 4, dtype=np.int64)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i


def words(seq, k):
    """Integer codes of all k-letter words of seq (str of A, C, G, T)."""
    c = _CODE[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    n = len(c) - k + 1
    out = np.zeros(n, dtype=np.int64)
    for j in range(k):
        out = out * 4 + c[j:j + n]
    return out


class Anchor:
    __slots__ = ("accession", "contig", "start", "strand", "kind", "array", "up", "foot", "down", "next_repeat_within_320")

    def __init__(self, row):
        (self.accession, self.contig, start, self.strand, self.kind, array, self.up, self.foot, self.down) = row
        self.start, self.array = int(start), int(array)


def load(path, lookalike_kinds=("lookalike3:marine", "lookalike_noAT:marine")):
    """Called repeats of every genome, plus look-alike places of the wanted
    kinds that are usable and at least FAR letters from any called repeat
    (per genome at most as many as it has called marine repeats, in a seeded
    random order, so that a shorter prefix is again a random sample).
    The file holds one genome after another, so it is read genome by genome.
    Returns (called anchors, {accession: [look-alike anchors in drawing order]})."""
    called, looks = [], {}

    def finish(rows):
        if not rows:
            return
        acc = rows[0].accession
        real = [a for a in rows if ":" not in a.kind]
        starts = defaultdict(list)
        for a in real:
            starts[a.contig].append(a.start)
        for a in real:
            if a.strand == "+":
                lo, hi = a.start + 18, a.start + 18 + 320            # letters after the AT, forward coordinates
            else:
                lo, hi = a.start - 320, a.start
            a.next_repeat_within_320 = any(x != a.start and x < hi and x + 18 > lo for x in starts[a.contig])
        called.extend(real)
        n_marine = sum(a.kind == "marine" for a in real)
        cand = [a for a in rows if a.kind in lookalike_kinds and usable(a)
                and all(abs(x - a.start) >= FAR for x in starts.get(a.contig, []))]
        cand.sort(key=lambda a: (a.contig, a.start, a.strand))
        random.Random(f"cc225:lookalike:{acc}").shuffle(cand)
        for a in cand:
            a.next_repeat_within_320 = False
        if n_marine and cand:
            looks[acc] = cand[:n_marine]

    rows = []
    with gzip.open(path, "rt", encoding="ascii", newline="") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if ":" in f[4] and f[4] not in lookalike_kinds:
                continue
            if rows and rows[0].accession != f[0]:
                finish(rows)
                rows = []
            rows.append(Anchor(f))
    finish(rows)
    return called, looks


def usable(a):
    if len(a.up) != FLANK or len(a.down) != FLANK:
        return False
    return set(a.up[FLANK - WIN[1]:FLANK - WIN[0]] + a.down[WIN[0]:WIN[1]]) <= set("ACGT")


def side_windows(a, mirror):
    """(window that must match, window that must share nothing), both read in
    the repeat's direction."""
    before = a.up[FLANK - WIN[1]:FLANK - WIN[0]]
    after = a.down[WIN[0]:WIN[1]]
    return (before, after) if mirror else (after, before)


def find_families(anchors, genomes, mirror=False):
    """Returns (family id per anchor, list of qualifying pairs (i, j, offset
    difference), number of words skipped as too common). `anchors` must be
    usable and free of duplicates; `genomes[i]` is the set of accessions that
    carry anchor i."""
    n = len(anchors)
    if n < 2:
        return list(range(n)), [], 0
    match_w = [side_windows(a, mirror)[0] for a in anchors]
    codes = np.stack([words(w, K_MATCH) for w in match_w])            # n x 186
    n_off = codes.shape[1]
    flat = codes.ravel()
    order = np.argsort(flat, kind="stable")
    sc = flat[order]
    who = (order // n_off).astype(np.int64)
    off = (order % n_off).astype(np.int64)
    bounds = np.flatnonzero(np.diff(sc)) + 1
    starts = np.concatenate(([0], bounds))
    ends = np.concatenate((bounds, [len(sc)]))
    sizes = ends - starts
    triples, held = [], 0
    skipped = int((sizes > BUCKET_CAP).sum())
    for m in np.unique(sizes):
        if m < 2 or m > BUCKET_CAP:
            continue
        st_all = starts[sizes == m]
        a_i, a_j = np.triu_indices(m, 1)
        step = max(1, PAIR_BATCH // len(a_i))                          # runs per batch: bounded memory
        for s0 in range(0, len(st_all), step):
            idx = st_all[s0:s0 + step, None] + np.arange(m)[None, :]
            wi, wj = who[idx][:, a_i].ravel(), who[idx][:, a_j].ravel()
            oi, oj = off[idx][:, a_i].ravel(), off[idx][:, a_j].ravel()
            keep = wi != wj
            wi, wj, oi, oj = wi[keep], wj[keep], oi[keep], oj[keep]
            swap = wi > wj
            wi2, wj2 = np.where(swap, wj, wi), np.where(swap, wi, wj)
            d = np.where(swap, oj - oi, oi - oj)                       # offset in i minus offset in j
            triples.append(np.unique((wi2 * n + wj2) * 1024 + (d + 512)))
            held += len(triples[-1])
            if held > 10 * PAIR_BATCH:
                triples = [np.unique(np.concatenate(triples))]
                held = len(triples[0])
    if not triples:
        return list(range(n)), [], skipped
    packed = np.unique(np.concatenate(triples))
    pi, pj, pd = packed // 1024 // n, packed // 1024 % n, packed % 1024 - 512
    # exact count of shared words at that offset difference
    counts = np.zeros(len(packed), dtype=np.int64)
    cols = np.arange(n_off)[None, :]
    for s in range(0, len(packed), 20000):
        e = min(len(packed), s + 20000)
        ci = codes[pi[s:e]]
        jc = cols - pd[s:e, None]
        valid = (jc >= 0) & (jc < n_off)
        cj = codes[pj[s:e, None], np.clip(jc, 0, n_off - 1)]
        counts[s:e] = ((ci == cj) & valid).sum(1)
    ok = counts >= MIN_SHARED
    pi, pj, pd, counts = pi[ok], pj[ok], pd[ok], counts[ok]
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, j in zip(pi.tolist(), pj.tolist()):
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[max(ri, rj)] = min(ri, rj)
    family = [find(i) for i in range(n)]
    # the other side must share no 12-letter word
    excl = {}
    pairs = {}
    for i, j, d, c in zip(pi.tolist(), pj.tolist(), pd.tolist(), counts.tolist()):
        if len(genomes[i] | genomes[j]) < 2:                              # one and the same single genome
            continue
        for x in (i, j):
            if x not in excl:
                excl[x] = frozenset(words(side_windows(anchors[x], mirror)[1], K_EXCLUDE).tolist())
        if excl[i].isdisjoint(excl[j]):
            if (i, j) not in pairs or c > pairs[(i, j)][1]:
                pairs[(i, j)] = (d, c)
    return family, [(i, j, d) for (i, j), (d, c) in sorted(pairs.items())], skipped


def strip(a):
    """The letters compared position by position: PROFILE before, the 18 of the repeat, PROFILE after."""
    return a.up[FLANK - PROFILE:] + a.foot + a.down[:PROFILE]


def score(pair_list, anchors):
    """Per-position (matches, compared) over pairs; positions with a non-ACGT letter are skipped."""
    L = 2 * PROFILE + 18
    eq = np.zeros(L, dtype=np.int64)
    tot = np.zeros(L, dtype=np.int64)
    for i, j in pair_list:
        x, y = strip(anchors[i]), strip(anchors[j])
        for p in range(L):
            if x[p] in "ACGT" and y[p] in "ACGT":
                tot[p] += 1
                eq[p] += x[p] == y[p]
    return eq, tot


def pct(eq, tot):
    return f"{100 * eq / tot:.1f}" if tot else "NA"


def unique_usable(anchors):
    """(unique usable anchors in sorted order, the set of genomes of each)."""
    index, uniq, genomes = {}, [], []
    for a in sorted(anchors, key=lambda a: (a.accession, a.contig, a.start, a.strand)):
        if not usable(a):
            continue
        key = a.up + a.foot + a.down
        if key in index:
            genomes[index[key]].add(a.accession)
        else:
            index[key] = len(uniq)
            uniq.append(a)
            genomes.append({a.accession})
    return uniq, genomes


def run(name, anchors, draws, mirror=False, seed="cc225"):
    """One anchor set through the program. Returns (summary row, profile rows, pair rows)."""
    uniq, genomes = unique_usable(anchors)
    family, pairs, skipped = find_families(uniq, genomes, mirror)
    if skipped:
        print(f"   [{name}] {skipped} very common 15-letter words proposed no pairs", file=sys.stderr)
    by_family = defaultdict(list)
    for i, j, d in pairs:
        by_family[family[i]].append((i, j, d))
    fams = sorted(by_family)
    L = 2 * PROFILE + 18
    b0, b1, a0, a1 = PROFILE - 10, PROFILE, PROFILE + 18, PROFILE + 18 + 7
    eq_sum, tot_sum = np.zeros(L), np.zeros(L)
    before, after, weak, diag0, before7, after10 = [], [], [], [], [], []
    first = None
    for draw in range(draws):
        rng = random.Random(f"{seed}:{name}:{draw}")
        chosen = [rng.choice(by_family[f]) for f in fams]
        eq, tot = score([(i, j) for i, j, _ in chosen], uniq)
        eq_sum += eq
        tot_sum += tot
        if tot[b0:b1].sum() and tot[a0:a1].sum():
            before.append(100 * eq[b0:b1].sum() / tot[b0:b1].sum())
            after.append(100 * eq[a0:a1].sum() / tot[a0:a1].sum())
            before7.append(100 * eq[b1 - 7:b1].sum() / max(1, tot[b1 - 7:b1].sum()))
            after10.append(100 * eq[a0:a0 + 10].sum() / max(1, tot[a0:a0 + 10].sum()))
        n_weak = 0
        for i, j, _ in chosen:
            x, y = uniq[i].down[:7], uniq[j].down[:7]
            n_weak += sum(p == q for p, q in zip(x, y)) < 6
        weak.append(100 * n_weak / len(chosen) if chosen else 0)
        diag0.append(100 * sum(d == 0 for _, _, d in chosen) / len(chosen) if chosen else 0)
        if draw == 0:
            first = chosen
    # unrelated pairs: different families, different genomes
    rng = random.Random(f"{seed}:{name}:unrelated")
    unrelated = []
    if len(uniq) > 10:
        tries = 0
        while len(unrelated) < N_UNRELATED and tries < 20 * N_UNRELATED:
            tries += 1
            i, j = rng.randrange(len(uniq)), rng.randrange(len(uniq))
            if family[i] != family[j] and len(genomes[i] | genomes[j]) >= 2:
                unrelated.append((i, j))
    ueq, utot = score(unrelated, uniq)

    def mean(v):
        return f"{sum(v) / len(v):.1f}" if v else "NA"

    def rng_(v):
        return f"{min(v):.1f}-{max(v):.1f}" if v else "NA"

    n_multi = sum(1 for c in Counter(family).values() if c > 1)
    # a reading without any random draw, for comparison with the second program:
    # per family the first pair in sorted order of (accession, contig, start, strand)
    deq, dtot = score([min(by_family[f])[:2] for f in fams], uniq)
    summary = [name, len(anchors), len(uniq), n_multi, len(fams), len(pairs),
               mean(before), rng_(before), mean(after), rng_(after),
               pct(ueq[b0:b1].sum(), utot[b0:b1].sum()), pct(ueq[a0:a1].sum(), utot[a0:a1].sum()),
               mean(weak), mean(diag0), draws,
               int(deq[b0:b1].sum()), int(dtot[b0:b1].sum()), int(deq[a0:a1].sum()), int(dtot[a0:a1].sum()),
               mean(before7), mean(after10), skipped]
    labels = [str(p) for p in range(-PROFILE, 0)] + [f"r{p}" for p in range(1, 17)] + ["A", "T"] + \
             [f"+{p}" for p in range(1, PROFILE + 1)]
    profile = [[name, labels[p], pct(eq_sum[p], tot_sum[p]), int(tot_sum[p] / draws) if draws else 0,
                pct(ueq[p], utot[p])] for p in range(L)]
    pair_rows = []
    for i, j, d in first or []:
        x, y = uniq[i], uniq[j]
        nb = sum(p == q for p, q in zip(x.up[-10:], y.up[-10:]))
        na = sum(p == q for p, q in zip(x.down[:7], y.down[:7]))
        pair_rows.append([name, x.accession, x.contig, x.start, x.strand, y.accession, y.contig, y.start, y.strand,
                          d, nb, na, x.up[-10:] + "|" + x.foot + "|" + x.down[:12],
                          y.up[-10:] + "|" + y.foot + "|" + y.down[:12]])
    return summary, profile, pair_rows


def matched_lookalikes(looks, real):
    """As many look-alike anchors per genome as the genome has unique usable real ones."""
    need = Counter(a.accession for a in unique_usable(real)[0])
    out = []
    for acc in sorted(need):
        out += looks.get(acc, [])[:need[acc]]
    return out


def main():
    data_dir, results, tag = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    draws = 20
    for a in sys.argv[4:]:
        if a.startswith("draws="):
            draws = int(a.split("=")[1])
    anchors, looks = load(data_dir / f"{tag}_site_flanks.tsv.gz")
    marine = [a for a in anchors if a.kind == "marine"]
    chryseo = [a for a in anchors if a.kind == "chryseo"]
    in_arrays = [a for a in marine if a.array and not a.next_repeat_within_320]
    look_m = matched_lookalikes(looks, marine)
    with open(results / f"{tag}_genomes.tsv", newline="", encoding="utf-8") as fh:
        reps = {g["accession"] for g in csv.DictReader(fh, delimiter="\t") if g["set"] == "gtdb-rep"}
    jobs = [
        ("marine repeats, all", marine, False),
        ("marine repeats in arrays, no further repeat within 320 after the AT", in_arrays, False),
        ("Chryseobacterium repeats, all", chryseo, False),
        ("both variants, all", marine + chryseo, False),
        ("both variants, one genome per species (GTDB representatives)",
         [a for a in marine + chryseo if a.accession in reps], False),
        ("marine repeats, one genome per species (GTDB representatives)",
         [a for a in marine if a.accession in reps], False),
        ("marine repeats not in arrays", [a for a in marine if not a.array], False),
        ("CONTROL mirror: marine repeats, sides swapped", marine, True),
        ("CONTROL look-alike places far from repeats (marine sequences)", look_m, False),
        ("CONTROL look-alike places, sides swapped", look_m, True),
    ]
    summaries, profiles, pair_rows = [], [], []
    for name, sel, mirror in jobs:
        s, p, r = run(name, sel, draws, mirror)
        summaries.append(s)
        profiles += p
        pair_rows += r
        print(s[0], "| anchors", s[1], "unique usable", s[2], "| families with a pair", s[4],
              "| before", s[6], "after", s[8], "| unrelated", s[10], s[11], flush=True)

    def write(name, header, rows):
        with open(results / f"{tag}_{name}.tsv", "w", newline="\n", encoding="utf-8") as fh:
            fh.write("\t".join(header) + "\n")
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")

    write("cassette_summary",
          ["anchor_set", "anchors", "unique_usable_anchors", "families_with_2plus_anchors", "families_with_a_pair",
           "qualifying_pairs", "pct_identity_10_before_repeat", "range_over_draws_before",
           "pct_identity_7_after_AT", "range_over_draws_after", "unrelated_pct_before", "unrelated_pct_after",
           "pct_pairs_fewer_than_6_of_7_after_AT", "pct_pairs_same_offset", "draws",
           "first_pair_equal_before", "first_pair_compared_before", "first_pair_equal_after",
           "first_pair_compared_after", "pct_identity_7_before_repeat", "pct_identity_10_after_AT",
           "common_words_skipped"], summaries)
    write("cassette_profile", ["anchor_set", "position", "pct_identity", "pairs_per_draw", "unrelated_pct_identity"], profiles)
    write("cassette_pairs",
          ["anchor_set", "accession_1", "contig_1", "start_1", "strand_1", "accession_2", "contig_2", "start_2",
           "strand_2", "offset_difference", "equal_of_10_before", "equal_of_7_after",
           "letters_1", "letters_2"], pair_rows)


if __name__ == "__main__":
    main()
