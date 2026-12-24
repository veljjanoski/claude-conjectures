"""Compare the main program's tables with the independent second count.

Usage:
    python -I compare_recount.py PREFIX RECOUNT_REPEATS.tsv RECOUNT_COUNTS.txt
PREFIX is the prefix of the main program's tables (collect.py,
halfsite_stats.py, codon_tests.py, strain_pairs.py). Prints one line per
section: how many values were compared and how many differ, then the first
differences.
"""
import csv
import sys
from collections import Counter, defaultdict

TARGET = ("AAG", "AAGC")


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def report(name, mine, theirs):
    keys = sorted(set(mine) | set(theirs), key=str)
    bad = [k for k in keys if mine.get(k) != theirs.get(k)]
    print(f"{name}: {len(keys)} compared, {len(bad)} differ")
    for k in bad[:10]:
        print("    ", k, "main:", mine.get(k), "second:", theirs.get(k))
    return len(bad)


def main():
    prefix, rep_path, count_path = sys.argv[1:4]
    counts = {}
    with open(count_path) as fh:
        for line in fh:
            if "\t" in line:
                k, v = line.rstrip("\n").split("\t")
                counts[k] = int(v)
    total = 0

    # every AAG/AAGC repeat
    mine, theirs = {}, {}
    for r in read(prefix + "_repeats.tsv"):
        if r["class"] in TARGET:
            sites = tuple(sorted((int(p.split(":")[0]), p.split(":")[1])
                                 for p in r["sites"].split(",") if p != "."))
            mine[(r["accession"], r["contig"], r["start"], r["end"])] = (
                r["length"], r["unit"], r["class"], r["orientation"], sites,
                r["distance_main"], r["distance_strict"], r["distance_loose"], r["coding"])
    for r in read(rep_path):
        sites = tuple(sorted((int(p.split(":")[0]), p.split(":")[1])
                             for p in r["half_sites"].split(",") if p not in (".", "")))
        theirs[(r["accession"], r["contig"], r["start"], r["end"])] = (
            r["length"], r["unit"], r["class"], r["orientation"], sites,
            r["distance_main"], r["distance_strict"], r["distance_loose"], r["coding"])
    total += report("AAG/AAGC repeats, row by row (length, unit, class, orientation, "
                    "half-sites, three distances, coding status)", mine, theirs)

    # the thirteen readings
    fields = ["gene_genomes", "gene_genomes_with_near_repeat", "near_repeats", "near_repeats_with_site",
              "control_genomes", "control_genomes_with_repeat", "control_repeats",
              "control_repeats_with_site", "far_repeats", "far_repeats_with_site", "fragment_genomes"]
    mine, theirs = {}, {}
    for row in read(prefix + "_headline.tsv"):
        for f in fields:
            mine[(row["reading"], f)] = int(row[f])
            theirs[(row["reading"], f)] = counts.get(f"{row['reading']}.{f}")
    total += report("headline counts, 13 readings", mine, theirs)

    # main reading, split by coding status and unit
    label = {"inside a gene, same strand": "coding", "inside a gene, other strand": "coding",
             "at a gene edge": "partial", "outside genes": "noncoding"}
    mine = Counter()
    for row in read(prefix + "_split.tsv"):
        if row["place"] not in ("near", "far", "control"):
            continue
        if row["split_by"] == "coding":
            key = "coding:" + label[row["value"]]
        elif row["split_by"] == "unit":
            key = "class:" + row["value"]
        else:
            continue
        mine[(row["place"], key, "repeats")] += int(row["repeats"])
        mine[(row["place"], key, "with_site")] += int(row["with_site"])
    theirs = {}
    for place in ("near", "far", "control"):
        for key in ("coding:coding", "coding:partial", "coding:noncoding", "class:AAG", "class:AAGC"):
            for what, name in (("repeats", f"main.{place}_repeats.{key}"),
                               ("with_site", f"main.{place}_repeats_with_site.{key}")):
                if name in counts or (place, key, what) in mine:
                    theirs[(place, key, what)] = counts.get(name)
                    mine.setdefault((place, key, what), 0)
    total += report("main reading split by coding status and unit", dict(mine), theirs)

    # other repeat units
    mine, theirs = {}, {}
    for row in read(prefix + "_other.tsv"):
        if row["repeats"] == "other units, whole genome":
            g = row["genomes"].split()[0]
            mine[(g, "repeats")] = int(row["count"])
            mine[(g, "with_site")] = int(row["with_site_gap_0_3"])
    for g in ("gene", "control", "fragment"):
        for what, name in (("repeats", "repeats"), ("with_site", "repeats_with_site")):
            key = f"other_classes.{g}.{name}"
            if key in counts or (g, what) in mine:
                theirs[(g, what)] = counts.get(key)
                mine.setdefault((g, what), 0)
    total += report("repeats of other units", mine, theirs)

    # codon before the alanine
    rows = [r for r in read(prefix + "_codon_repeats.tsv") if r["codon_before_ala"]]
    mine = {"repeats": len(rows), "ends_TT": sum(r["codon_before_ala"].endswith("TT") for r in rows),
            "other_synonymous_end_TT": sum(int(r["same_aa_tt"]) for r in rows),
            "other_synonymous": sum(int(r["same_aa_all"]) for r in rows)}
    theirs = {k: counts.get("codon_before_alanine." + k) for k in mine}
    total += report("codon before the alanine", mine, theirs)

    # pairs of copies
    bands = {"0": (0, 0), "1-3": (1, 3), "1-9": (1, 9), "10-30": (10, 30)}
    mine = Counter()
    loci = defaultdict(set)
    for p in read(prefix + "_strain_pairs.tsv"):
        if float(p["mean_length"]) < 18:
            continue
        for band, (lo, hi) in bands.items():
            if lo <= int(p["flank_mismatches"]) <= hi:
                mine[(p["kind"], band, "pairs")] += 1
                mine[(p["kind"], band, "differ")] += int(p["differ"])
                loci[(p["kind"], band)].add(p["locus"])
    for k, v in loci.items():
        mine[k + ("loci",)] = len(v)
    theirs = {}
    for kind in ("near, half-site", "near, other", "far", "control"):
        for band in bands:
            for what in ("pairs", "differ", "loci"):
                key = f"copies.{kind}.mismatches {band}.{what}"
                if key in counts or (kind, band, what) in mine:
                    theirs[(kind, band, what)] = counts.get(key)
                    mine.setdefault((kind, band, what), 0)
    total += report("pairs of copies (mean length 18+), by kind and mismatch band", dict(mine), theirs)
    print("TOTAL DIFFERENCES:", total)


if __name__ == "__main__":
    main()
