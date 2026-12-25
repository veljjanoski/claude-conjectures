"""Known-answer control for the repeat mapper and the array caller, on real
genomes: made-up repeats and look-alikes are written into genomes that have
no array, and the calls are compared with what was planted.

In the longest contig of each of N genomes without an array (seeded draw):
  true arrays   3, 5 and 8 units on one strand, each unit one of the five
                sequences with 0, 1 or 2 changed letters, followed by AT,
                300 to 4,000 letters apart (start to start)
  decoys        five units with 3 changed letters; five good units not
                followed by AT; three good units 4,001 to 5,000 apart; four
                good units on alternating strands; two good units
What a planted unit SHOULD give is worked out at planting time with a slow,
separate check (fewest changed letters against any of the five, and the two
letters after it), because three changed letters of one sequence can land
within two of another.

Writes RESULTS/<tag>_planted.tsv.

Usage:
    python -I planted_control.py RESULTS_DIR TAG DATA_DIR [n=20]
"""
import csv
import gzip
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import repeats as R


def longest_contig(path):
    best, name, parts = "", None, []
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                seq = "".join(parts)
                if len(seq) > len(best):
                    best = seq
                parts = []
            else:
                parts.append(line.strip().upper())
    seq = "".join(parts)
    return seq if len(seq) > len(best) else best


def changed(seq, k, rng):
    s = list(seq)
    for i in rng.sample(range(len(s)), k):
        s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
    return "".join(s)


def truth(unit18):
    """(is a repeat under the page rule, fewest changed letters) by a slow separate check."""
    mm = min(sum(a != b for a, b in zip(unit18[:16], v)) for v in R.VARIANTS)
    return mm <= 2 and unit18[16:] == "AT", mm


def main():
    results, tag, data_dir = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    n = 20
    for a in sys.argv[4:]:
        if a.startswith("n="):
            n = int(a.split("=")[1])
    with open(results / f"{tag}_genomes.tsv", newline="", encoding="utf-8") as fh:
        clean = sorted(g["accession"] for g in csv.DictReader(fh, delimiter="\t")
                       if g["arrays"] == "0" and int(g["total_length"]) > 1_500_000)
    rng = random.Random("cc225:planted")
    chosen = sorted(rng.sample(clean, min(n, len(clean))))
    tally = Counter()
    used = 0
    for acc in chosen:
        files = sorted((data_dir / "genomes" / acc).glob("*_genomic.fna.gz"))
        if not files:
            continue
        seq = longest_contig(files[0])
        if len(seq) < 400_000:
            continue
        used += 1
        base_sites = R.call_sites(R.raw_sites(seq, 3))[0]
        base = {(s[0], s[1]) for s in base_sites}
        seq = list(seq)
        constructs = []                      # (category, [(start, strand, unit18)], expect_array)
        slots = list(range(20_000, len(seq) - 60_000, 45_000))
        rng.shuffle(slots)
        plan = [("true array of 3", 3), ("true array of 5", 5), ("true array of 8", 8),
                ("decoy: 3 changed letters", 5), ("decoy: not followed by AT", 5),
                ("decoy: more than 4,000 apart", 3), ("decoy: alternating strands", 4), ("decoy: two units only", 2)]
        if len(slots) < len(plan):
            continue
        for (cat, k), origin in zip(plan, slots):
            strand = rng.choice("+-")
            pos, units = origin, []
            for u in range(k):
                v = rng.choice(R.VARIANTS)
                if cat == "decoy: 3 changed letters":
                    unit = changed(v, 3, rng) + "AT"
                elif cat == "decoy: not followed by AT":
                    unit = changed(v, rng.randrange(3), rng) + rng.choice(["AA", "GT", "TA", "AC", "CG"])
                else:
                    unit = changed(v, rng.randrange(3), rng) + "AT"
                st = strand if cat != "decoy: alternating strands" else "+-"[u % 2]
                units.append((pos, st, unit))
                if cat == "decoy: more than 4,000 apart":
                    pos += rng.randrange(4001, 5001)
                else:
                    pos += rng.randrange(300, 4001) if cat != "decoy: alternating strands" else rng.randrange(300, 1300)
            for p, st, unit in units:
                seq[p:p + 18] = unit if st == "+" else R.revcomp(unit)
            constructs.append((cat, units))
        text = "".join(seq)
        sites, _ = R.call_sites(R.raw_sites(text, 3))
        called = {(s[0], s[1]) for s in sites}
        arrays = R.call_arrays(sites)
        array_sets = [frozenset((s[0], s[1]) for s in a) for a in arrays]
        planted_all = set()
        for cat, units in constructs:
            exp = {(p, st) for p, st, unit in units if truth(unit)[0]}
            planted_all |= {(p, st) for p, st, _ in units}
            got = {(p, st) for p, st, _ in units if (p, st) in called}
            tally[(cat, "units planted")] += len(units)
            tally[(cat, "units that should be called")] += len(exp)
            tally[(cat, "units called")] += len(got)
            tally[(cat, "wrongly called or missed")] += len(exp ^ got)
            want_array = cat.startswith("true array")
            tally[(cat, "arrays expected")] += int(want_array)
            exact = frozenset((p, st) for p, st, _ in units) in array_sets
            touching = sum(1 for a in array_sets if a & {(p, st) for p, st, _ in units})
            tally[(cat, "arrays called exactly as planted")] += int(exact)
            tally[(cat, "arrays called touching the construct")] += touching
        extra = called - planted_all - base
        tally[("whole contig", "calls that are neither planted nor there before")] += len(extra)
        tally[("whole contig", "calls there before planting")] += len(base)
        tally[("whole contig", "of those, lost after planting")] += len(base - called)
    cats = []
    for cat, _ in tally:
        if cat not in cats:
            cats.append(cat)
    with open(results / f"{tag}_planted.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("construct\tmeasure\tcount\n")
        for cat in cats:
            for (c, m), v in tally.items():
                if c == cat:
                    fh.write(f"{cat}\t{m}\t{v}\n")
        fh.write(f"genomes used\t\t{used}\n")
    for (c, m), v in tally.items():
        print(c.ljust(34), m.ljust(48), v)
    print("genomes used", used)


if __name__ == "__main__":
    main()
