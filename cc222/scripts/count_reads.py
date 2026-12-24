"""Decide, for each captured sequencing read, whether it shows an insert
locus WITH the insert or WITHOUT it, and count the splicing control.

Insert loci
-----------
Each window (make_words.py) is a stretch of an insert-carrying genome: the
hairpin with up to 100 letters on each side. The insert's place in it is
    the DNA-level insert of boundaries.py, when another genome has the same
    stretch without it (its left edge may fall anywhere in `edge_range`
    because of letters repeated at the two edges), or else
    the hairpin itself with PAD letters on each side.
A read (tried in both directions) is laid on the window:

    retained   the read follows the window in one piece, from at least FLANK
               letters before the insert to at least FLANK letters after it
    removed    the read follows the window up to a point, skips 20-130
               letters that include the whole insert (exactly the insert when
               its edges are known), and follows it again, with at least FLANK
               letters on each side

Mismatches are counted separately on the left flank, in the insert and on
the right flank. `middle` is the number of window letters between the two
flanks as the read shows them (the insert with its slack for a retained read,
the slack alone for a removed one): a read of n letters can sit in
n - middle - 2 x FLANK + 1 places and still count, so retained reads have
fewer chances than removed ones. summary.py gives the raw counts and the
counts corrected for this. Each read is kept once, for the window it fits best (fewest
flank mismatches). The cut-offs (flank mismatches, flank length, insert
mismatches) are applied when the table is summed, so variants need no second
pass.

Splicing control
----------------
For Micromonas introns (micromonas_words.py) a read counts as "spliced" when
it holds the 30-letter exon-exon word and as "unspliced" when it holds one of
the two exon-intron words.

Writes OUT_PREFIX.reads.tsv (one line per read at an insert locus) and
OUT_PREFIX.introns.tsv (one line per run and intron).

Usage:
    python -I count_reads.py HITS_DIR RUNS.tsv WINDOWS.tsv BOUNDS.inserts.tsv INTRONS.tsv OUT_PREFIX
                             [CAPTURE_WORDS.txt]

With CAPTURE_WORDS.txt (the word list the reads were captured with), windows
that the list does not cover are left out.
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import hairpin  # noqa: E402

K = 12
FLANK = 30
PAD = 10
MIN_DEL, MAX_DEL = 20, 130
MAX_FLANK_MM_KEPT = 3
MIN_VOTES = 5
MIN_FLANK_KEPT = 20


def load_windows(windows_path, bounds_path):
    with open(bounds_path, newline="", encoding="utf-8") as fh:
        bounds = {r["locus"]: r for r in csv.DictReader(fh, delimiter="\t")}
    wins = []
    with open(windows_path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            w = dict(r)
            w["seq"] = r["window"]
            hs = int(r["hairpin_start"]) - int(r["window_start"])
            he = int(r["hairpin_end"]) - int(r["window_start"])
            b = bounds.get(r["locus"], {})
            if b.get("dna_insert") and b.get("edge_range"):
                x0, x1 = (int(v) for v in b["edge_range"].split("-"))
                w["known"], w["x0"], w["x1"], w["D"] = True, x0, x1, int(b["dna_insert"])
            else:
                w["known"], w["x0"], w["x1"], w["D"] = False, max(0, hs - PAD), max(0, hs - PAD), \
                    (he + PAD + 1) - max(0, hs - PAD)
                w["hs"], w["he"] = hs, he
            wins.append(w)
    return wins


def build_index(wins):
    index = defaultdict(list)
    for wi, w in enumerate(wins):
        s = w["seq"]
        for i in range(len(s) - K + 1):
            index[s[i:i + K]].append((wi, i))
    return index


def lay_single(read, w, d):
    """Read on one diagonal d (read letter i sits on window letter i + d).
    Returns None or (left_len, right_len, mm_left, mm_insert, mm_right)."""
    s, n = w["seq"], len(read)
    ins_lo, ins_hi = w["x0"], w["x1"] + w["D"]          # insert (with its ambiguity) is [ins_lo, ins_hi)
    lo, hi = max(0, d), min(len(s), d + n)              # window letters covered
    if lo > ins_lo - MIN_FLANK_KEPT or hi < ins_hi + MIN_FLANK_KEPT:
        return None
    mm = [0, 0, 0]
    for p in range(lo, hi):
        if read[p - d] != s[p]:
            mm[0 if p < ins_lo else (1 if p < ins_hi else 2)] += 1
    return ins_lo - lo, hi - ins_hi, mm[0], mm[1], mm[2]


def lay_split(read, w, d1, d2):
    """Read whose first part sits on diagonal d1 and the rest on d2 > d1: the
    read lacks d2 - d1 window letters. Returns None or
    (left_len, right_len, mm_left, mm_right, del_start_lo, del_start_hi, del_len)."""
    s, n, W = w["seq"], len(read), len(w["seq"])
    D = d2 - d1
    left = [0] * (n + 1)          # mismatches of read[:j] on d1
    for i in range(n):
        p = i + d1
        left[i + 1] = left[i] + (1 if 0 <= p < W and read[i] != s[p] else 0)
    right = [0] * (n + 1)         # mismatches of read[j:] on d2
    for i in range(n - 1, -1, -1):
        p = i + d2
        right[i] = right[i + 1] + (1 if 0 <= p < W and read[i] != s[p] else 0)
    # the break j must leave window letters on both sides
    j_min, j_max = max(1, -d1 + 1), min(n - 1, W - d2 - 1)
    if j_min > j_max:
        return None
    best = min(left[j] + right[j] for j in range(j_min, j_max + 1))
    js = [j for j in range(j_min, j_max + 1) if left[j] + right[j] == best]
    j_lo, j_hi = js[0], js[-1]
    # the removed window letters are [j + d1, j + d2)
    if w["known"]:
        ok = D == w["D"] and not (j_hi + d1 < w["x0"] or j_lo + d1 > w["x1"])
    else:
        ok = any(j + d1 <= w["hs"] and j + d2 > w["he"] for j in (j_lo, j_hi))
    if not ok:
        return None
    # flank lengths leave out the letters over which the break could slide
    # (the same letters are left out of the flanks of a "retained" read)
    left_len = j_lo - max(0, -d1)
    right_len = min(n, W - d2) - j_hi
    return left_len, right_len, left[j_lo], right[j_lo], j_lo + d1, j_hi + d1, D


def classify(read, wins, index):
    """Best placement of a read on any window: None or a dict."""
    best = None
    for orient, seq in (("+", read), ("-", hairpin.revcomp(read))):
        votes = defaultdict(Counter)
        for i in range(len(seq) - K + 1):
            for wi, p in index.get(seq[i:i + K], ()):
                votes[wi][p - i] += 1
        for wi, diag in votes.items():
            w = wins[wi]
            ranked = [d for d, c in diag.most_common(4) if c >= MIN_VOTES]
            cands = []
            for d in ranked[:2]:
                r = lay_single(seq, w, d)
                if r:
                    cands.append(dict(kind="retained", left=r[0], right=r[1], mm_l=r[2], mm_i=r[3],
                                      mm_r=r[4], del_len="", del_at="",
                                      middle=w["x1"] + w["D"] - w["x0"]))
            # A read without the insert lies on two diagonals. One of them
            # must have MIN_VOTES words; the other may have few (a flank of
            # 30 letters with two mismatches can hold no whole word at all),
            # so it is taken from every diagonal that has a word, and, where
            # the insert's length is known, also tried without any word.
            pairs = set()
            for d in ranked:
                for e in list(diag) + ([d - w["D"], d + w["D"]] if w["known"] else []):
                    d1, d2 = sorted((d, e))
                    if MIN_DEL <= d2 - d1 <= MAX_DEL:
                        pairs.add((d1, d2))
            for d1, d2 in sorted(pairs):
                r = lay_split(seq, w, d1, d2)
                if r:
                    cands.append(dict(kind="removed", left=r[0], right=r[1], mm_l=r[2], mm_i=0,
                                      mm_r=r[3], del_len=r[6], del_at=f"{r[4]}-{r[5]}",
                                      middle=r[5] - r[4]))
            for c in cands:
                if (min(c["left"], c["right"]) < MIN_FLANK_KEPT
                        or max(c["mm_l"], c["mm_r"]) > MAX_FLANK_MM_KEPT):
                    continue
                c.update(locus=w["locus"], orient=orient, wi=wi)
                key = (c["mm_l"] + c["mm_r"] + c["mm_i"], c["kind"] != "retained", w["locus"])
                if best is None or key < best[0]:
                    best = (key, c)
    return best[1] if best else None


def read_hits(path):
    """(name, sequence) pairs of a hits file: grep -B1 output, header line then read."""
    name = ""
    with open(path, encoding="ascii", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("@"):
                name = line[1:].split()[0]
            elif line and set(line) <= set("ACGTN"):
                yield name, line
                name = ""


def main():
    hits_dir, runs_path, windows_path, bounds_path, introns_path, prefix = sys.argv[1:7]
    with open(runs_path, newline="", encoding="utf-8") as fh:
        runs = list(csv.DictReader(fh, delimiter="\t"))
    wins = load_windows(windows_path, bounds_path)
    if len(sys.argv) > 7:
        # only windows whose reads were captured: every 20-letter word that
        # make_words.py takes from the window must be in the capture list
        with open(sys.argv[7]) as fh:
            captured = set(fh.read().split())
        kept = [w for w in wins
                if all(w["seq"][i:i + 20] in captured for i in range(0, len(w["seq"]) - 19, 5)
                       if set(w["seq"][i:i + 20]) <= set("ACGT"))]
        print(f"{len(kept)} of {len(wins)} windows were in the capture list "
              f"({sum(w['class'] == 'main' for w in kept)} of {sum(w['class'] == 'main' for w in wins)} main)",
              flush=True)
        wins = kept
    index = build_index(wins)
    words = {}
    with open(introns_path, newline="", encoding="utf-8") as fh:
        introns = list(csv.DictReader(fh, delimiter="\t"))
    for r in introns:
        for kind in ("spliced", "unspliced5", "unspliced3"):
            words[r[kind]] = (r["intron"], kind, "sense")
            words[hairpin.revcomp(r[kind])] = (r["intron"], kind, "antisense")
    wlen = len(introns[0]["spliced"])

    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    with open(prefix + ".reads.tsv", "w", newline="\n", encoding="utf-8") as out, \
            open(prefix + ".introns.tsv", "w", newline="\n", encoding="utf-8") as iout:
        out.write("run\trole\tfile\tread\tlocus\tclass\tgene\tgene_strand\tedges_known\tkind\tread_direction\t"
                  "left_len\tright_len\tmm_left\tmm_insert\tmm_right\tdel_len\tdel_at\tread_len\tmiddle\n")
        iout.write("run\trole\tintron\tfile\tread_direction\tspliced\tunspliced5\tunspliced3\n")
        for run in runs:
            acc = run["run_accession"]
            for n in (1, 2, 0):                       # 0: the file of a single-end run
                f = Path(hits_dir) / (f"{acc}_{n}.hits.txt" if n else f"{acc}.hits.txt")
                if not f.exists():
                    continue
                tally = defaultdict(Counter)
                kept = 0
                for name, seq in read_hits(f):
                    seen = set()
                    for i in range(len(seq) - wlen + 1):
                        hit = words.get(seq[i:i + wlen])
                        if hit and hit not in seen:
                            seen.add(hit)
                            tally[(hit[0], hit[2])][hit[1]] += 1
                    c = classify(seq, wins, index)
                    if c:
                        w = wins[c["wi"]]
                        # is the read written in the direction of the gene?
                        same = (c["orient"] == "+") == (w["gene_strand"] == "+")
                        out.write("\t".join(map(str, (
                            acc, run["role"], n, name, c["locus"], w["class"], w["gene"], w["gene_strand"],
                            int(w["known"]), c["kind"], "sense" if same else "antisense", c["left"],
                            c["right"], c["mm_l"], c["mm_i"], c["mm_r"], c["del_len"], c["del_at"],
                            len(seq), c["middle"]))) + "\n")
                        kept += 1
                for (intron, direction), t in sorted(tally.items()):
                    iout.write(f"{acc}\t{run['role']}\t{intron}\t{n}\t{direction}\t{t['spliced']}\t"
                               f"{t['unspliced5']}\t{t['unspliced3']}\n")
                print(f"  {f.name}: {kept} reads at insert loci, {len(tally)} intron/direction pairs",
                      flush=True)


if __name__ == "__main__":
    main()
