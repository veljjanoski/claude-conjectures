"""Compare each hairpin window with the same stretch of DNA in other genomes.

This is a check that uses no protein search at all. For every window of
WINDOWS.tsv (a hairpin with 100 letters on each side) the script looks, in
every genome of the lists given, for a contig that carries a 16-letter word
from the window's left part and one from its right part, on the same strand.
The distance between the two words tells whether the other genome has

    the same allele     distance as in the window           (delta = 0)
    a shorter allele    distance smaller by delta letters   (delta > 0)
    a longer allele     distance larger                     (delta < 0)

For a shorter allele the place of the missing letters is found by sliding a
gap of delta letters along the window and counting mismatches with the other
genome; the position with the fewest mismatches is the insert's left edge
(when several positions tie, all are reported: letters repeated at the two
edges make the edge ambiguous, not the joined sequence).

Writes:
    OUT_PREFIX.alleles.tsv   one row per window and other genome
    OUT_PREFIX.inserts.tsv   one row per window: counts of genomes by allele,
                             the commonest delta in 20..130, its edges and the
                             insert sequence

A comparison counts only when at most MAX_MISMATCH_FRACTION of the letters
compared differ (the missing letters are not compared and do not count).

Usage:
    python -I boundaries.py WINDOWS.tsv DATA_DIR OUT_PREFIX LIST.tsv [LIST.tsv ...]
    python -I boundaries.py inserts WINDOWS.tsv OUT_PREFIX.alleles.tsv OUT.inserts.tsv LIMIT

The second form rebuilds the per-window table from the saved comparisons
with another limit (for example 0.10 or 0.20), without reading any genome.
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import hairpin  # noqa: E402

K = 16
ARM = 80          # words are taken from the first and last ARM letters of the window
MAX_MISMATCH_FRACTION = 0.15    # of the letters compared; `inserts` rebuilds the table with another limit


def codes_of(seq):
    """Number of each K-letter word of seq (-1 when it holds a letter other than ACGT)."""
    x = hairpin.encode(seq).astype(np.int64)
    n = len(seq) - K + 1
    if n <= 0:
        return np.empty(0, dtype=np.int64)
    bad = (x == 4).astype(np.int64)
    xs = np.where(x == 4, 0, x)
    code = np.zeros(n, dtype=np.int64)
    nbad = np.zeros(n, dtype=np.int64)
    for k in range(K):
        code = code * 4 + xs[k:k + n]
        nbad += bad[k:k + n]
    code[nbad > 0] = -1
    return code


def word_code(word):
    c = 0
    for ch in word:
        c = c * 4 + "ACGT".index(ch)
    return c


def place_gap(window, other, delta):
    """Left edges x (0-based in window) at which removing window[x:x+delta]
    leaves the fewest mismatches with `other` (len(other) == len(window) - delta).
    Returns (list of x, mismatches)."""
    w = np.frombuffer(window.encode(), dtype=np.uint8)
    o = np.frombuffer(other.encode(), dtype=np.uint8)
    m = len(o)
    left = np.concatenate(([0], np.cumsum(w[:m] != o)))             # mismatches of window[:x] vs other[:x]
    right_cmp = (w[delta:] != o)                                    # window[x+delta+i] vs other[x+i], aligned at i
    right = np.concatenate((np.cumsum(right_cmp[::-1])[::-1], [0]))  # mismatches of window[x+delta:] vs other[x:]
    total = left + right
    best = int(total.min())
    return [int(i) for i in np.nonzero(total == best)[0]], best


def main():
    windows_path, data_dir, prefix = sys.argv[1:4]
    lists = sys.argv[4:]
    with open(windows_path, newline="", encoding="utf-8") as fh:
        windows = list(csv.DictReader(fh, delimiter="\t"))
    seeds = defaultdict(list)       # code -> [(window index, side, offset in window, strand)]
    for wi, w in enumerate(windows):
        s = w["window"]
        for side, lo, hi in (("L", 0, min(ARM, len(s)) - K + 1), ("R", max(0, len(s) - ARM), len(s) - K + 1)):
            for i in range(lo, hi):
                word = s[i:i + K]
                if set(word) <= set("ACGT"):
                    seeds[word_code(word)].append((wi, side, i, 1))
                    seeds[word_code(hairpin.revcomp(word))].append((wi, side, i, -1))
    seed_codes = np.array(sorted(seeds), dtype=np.int64)

    accs = []
    for path in lists:
        with open(path, newline="", encoding="utf-8") as fh:
            accs += [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
    accs = sorted(set(accs))

    rows = []
    for gi, acc in enumerate(accs, 1):
        files = sorted((Path(data_dir) / "genomes" / acc).glob("*_genomic.fna.gz"))
        if not files:
            continue
        for contig, seq in hairpin.read_fasta(files[0]):
            code = codes_of(seq)
            if len(code) == 0:
                continue
            # which words of the contig are seed words (seed_codes is sorted and has no repeats)
            at = np.minimum(np.searchsorted(seed_codes, code), len(seed_codes) - 1)
            pos = np.nonzero(seed_codes[at] == code)[0]
            if len(pos) == 0:
                continue
            found = defaultdict(lambda: {"L": [], "R": []})
            for p in pos.tolist():
                for wi, side, off, strand in seeds[int(code[p])]:
                    found[(wi, strand)][side].append((off, p))
            for (wi, strand), d in found.items():
                if not d["L"] or not d["R"]:
                    continue
                w = windows[wi]
                win = w["window"]
                if acc == w["genome"] and contig == w["contig"]:
                    continue                                   # the window itself
                # A word can occur more than once on a contig. Keep, on each
                # side, the words that agree on where the window lies (the
                # commonest offset between window and contig), then take the
                # outermost of them.
                def outermost(seeds, pick):
                    line = Counter((p - off) if strand == 1 else (p + off) for off, p in seeds)
                    top = max(line.items(), key=lambda kv: (kv[1], -abs(kv[0])))[0]
                    return pick((off, p) for off, p in seeds
                                if ((p - off) if strand == 1 else (p + off)) == top)
                i, u = outermost(d["L"], min)                  # outermost left word
                j, v = outermost(d["R"], max)                  # outermost right word
                # the window stretch between the two words, and the same in the other genome
                if strand == 1:
                    lo, hi = u, v + K
                else:
                    lo, hi = v, u + K
                if hi <= lo or hi - lo > len(win) + 400:
                    continue
                other = seq[lo:hi] if strand == 1 else hairpin.revcomp(seq[lo:hi])
                mine = win[i:j + K]
                delta = len(mine) - len(other)
                edges, mism, ins = "", "", ""
                if delta == 0:
                    mism = sum(a != b for a, b in zip(mine, other))
                elif 0 < delta <= 130 and len(other) >= 2 * K:
                    xs, mism = place_gap(mine, other, delta)
                    edges = f"{i + xs[0]}-{i + xs[-1]}"         # 0-based in the window, leftmost..rightmost
                    ins = mine[xs[0]:xs[0] + delta]
                rows.append((w["locus"], acc, contig, strand, len(mine), delta, mism, edges, ins))
        if gi % 500 == 0:
            print(f"  {gi} of {len(accs)}", file=sys.stderr, flush=True)

    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    with open(prefix + ".alleles.tsv", "w", newline="\n") as fh:
        fh.write("locus\tother_genome\tother_contig\tstrand\twindow_letters\tdelta\tmismatches\t"
                 "edge_range\tinsert\n")
        for r in sorted(rows):
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{len(rows)} comparisons")
    write_inserts(windows, rows, prefix + ".inserts.tsv", MAX_MISMATCH_FRACTION)


def compared(r):
    """Letters of the window stretch that are set against the other genome:
    all of them, less the ones the other genome lacks."""
    return r[4] - max(r[5], 0)


def write_inserts(windows, rows, out_path, max_mismatch):
    """One line per window: how many other genomes have the same stretch, how
    many a shorter one, and the commonest number of missing letters with its
    place. A comparison counts only when at most `max_mismatch` of the
    letters compared differ."""
    by = defaultdict(list)
    for r in rows:
        by[r[0]].append(r)
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="\n") as fh:
        fh.write("locus\tclass\tgenome\tgene\tprotein_insert\tgenomes_same_allele\tgenomes_shorter_20_130\t"
                 "genomes_other\tdna_insert\tgenomes_with_that_delta\tedge_range\tbest_mismatches\t"
                 "compared_letters\tinsert_seq\twindow_hairpin_start\twindow_hairpin_end\n")
        for w in windows:
            rs = by.get(w["locus"], [])
            clean = [r for r in rs if r[6] != "" and compared(r) > 0 and r[6] <= max_mismatch * compared(r)]
            same = {r[1] for r in clean if r[5] == 0}
            shorter = [r for r in clean if 20 <= r[5] <= 130]
            other = {r[1] for r in rs} - same - {r[1] for r in shorter}
            delta = n_delta = edges = best = comp = ins = ""
            if shorter:
                delta, _ = max(Counter(r[5] for r in shorter).items(), key=lambda kv: (kv[1], -kv[0]))
                pick = [r for r in shorter if r[5] == delta]
                n_delta = len({r[1] for r in pick})
                top = min(pick, key=lambda r: (r[6], r[1], r[2], r[7]))
                edges, best, comp, ins = top[7], top[6], compared(top), top[8]
            hp_start = int(w["hairpin_start"]) - int(w["window_start"])
            hp_end = int(w["hairpin_end"]) - int(w["window_start"])
            fh.write("\t".join(map(str, (w["locus"], w["class"], w["genome"], w["gene"], w["insert"],
                                         len(same), len({r[1] for r in shorter}), len(other), delta,
                                         n_delta, edges, best, comp, ins, hp_start, hp_end))) + "\n")
    print(f"wrote {out_path} (limit {max_mismatch})")


def inserts_again(argv):
    """Rebuild the .inserts.tsv table from a saved .alleles.tsv with another mismatch limit."""
    windows_path, alleles_path, out_path, limit = argv
    with open(windows_path, newline="", encoding="utf-8") as fh:
        windows = list(csv.DictReader(fh, delimiter="\t"))
    rows = []
    with open(alleles_path, newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        next(reader)
        for loc, acc, contig, strand, length, delta, mism, edges, ins in reader:
            rows.append((loc, acc, contig, int(strand), int(length), int(delta),
                         int(mism) if mism != "" else "", edges, ins))
    write_inserts(windows, rows, out_path, float(limit))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "inserts":
        inserts_again(sys.argv[2:])
    else:
        main()
