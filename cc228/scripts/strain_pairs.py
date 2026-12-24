"""Compare repeat lengths between copies of the same locus in genomes of one
species (the page's last section).

Reads the copies written by strain_copies.py. Two copies of a locus from
different genomes form a pair; the pair's "flank mismatches" are counted over
the 150 letters on each side (300 in all), and the pair "differs" when the two
repeats have different lengths. Only copies that are exact repeats of the
reference's unit, placed unambiguously, are used.

Loci of one species are not independent of each other (the same pair of
genomes is compared at each), so every count is also given with one pair per
species, and the odds ratios are computed both ways.

Repeat length itself affects how often a repeat changes, and the control
repeats are shorter on average, so the comparison is also given for pairs of
mean length 20+ and 22-36.

Kinds of locus:
  near, half-site   AAG/AAGC repeat within 10 kb of the gene with a half-site
  near, other       any other repeat within 10 kb of the gene
  far               AAG/AAGC repeat elsewhere in a genome with the gene
  control           AAG/AAGC repeat in a species without the gene

Usage:
    python -I strain_pairs.py COPIES.tsv OUT_PREFIX
Writes OUT_PREFIX_strain_pairs.tsv (every pair) and OUT_PREFIX_strain_summary.tsv.
"""
import csv
import math
import os
import random
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import strains  # noqa: E402

TARGET = ("AAG", "AAGC")


def kind_of(c):
    if c["role"] == "control":
        return "control"
    near = c["distance_main"] != "" and int(c["distance_main"]) <= 10000
    if near:
        return "near, half-site" if c["unit_class"] in TARGET and c["site"] == "1" else "near, other"
    return "far"


def odds_ratio(a, b, c, d):
    """Odds ratio of a/b against c/d (differ / same), with a Woolf 95% interval
    (0.5 added to every cell when one is empty) and Fisher's exact P."""
    from scipy.stats import fisher_exact
    p = fisher_exact([[a, b], [c, d]])[1]
    if min(a, b, c, d) == 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    o = (a * d) / (b * c)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return o, o * math.exp(-1.96 * se), o * math.exp(1.96 * se), p


def main():
    copies_path, prefix = sys.argv[1], sys.argv[2]
    by_locus = defaultdict(list)
    with open(copies_path, newline="") as fh:
        for c in csv.DictReader(fh, delimiter="\t"):
            if c["pure"] == "1" and c["candidates"] == "1":
                by_locus[c["locus"]].append(c)
    pairs = []
    for locus, copies in sorted(by_locus.items()):
        copies.sort(key=lambda c: c["genome"])
        for i in range(len(copies)):
            for j in range(i + 1, len(copies)):
                a, b = copies[i], copies[j]
                if a["genome"] == b["genome"]:
                    continue
                mm = strains.hamming(a["left"], b["left"]) + strains.hamming(a["right"], b["right"])
                la, lb = int(a["length"]), int(b["length"])
                pairs.append(dict(locus=locus, kind=kind_of(a), unit_class=a["unit_class"],
                                  genome_a=a["genome"], genome_b=b["genome"], length_a=la, length_b=lb,
                                  mean_length=(la + lb) / 2, flank_mismatches=mm, differ=int(la != lb),
                                  species=a["representative"],
                                  both_have_gene=int(a["genome_has_gene"] == b["genome_has_gene"] == "main"),
                                  neither_has_gene=int(a["genome_has_gene"] == b["genome_has_gene"] == "none")))
    cols = list(pairs[0]) if pairs else []
    with open(prefix + "_strain_pairs.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for p in pairs:
            fh.write("\t".join(str(p[c]) for c in cols) + "\n")

    kinds = ("near, half-site", "near, other", "far", "control")
    bands = {"0": (0, 0), "1-3 (up to 1%)": (1, 3), "1-9": (1, 9), "0-9": (0, 9), "10-30": (10, 30)}
    out = []

    def pick(kind, band, min_len=18, max_len=None, units=None, gene_filter=True):
        lo, hi = bands[band]
        sel = []
        for p in pairs:
            if p["kind"] != kind or not lo <= p["flank_mismatches"] <= hi or p["mean_length"] < min_len:
                continue
            if max_len is not None and p["mean_length"] > max_len:
                continue
            if units and p["unit_class"] not in units:
                continue
            if gene_filter and kind != "control" and not p["both_have_gene"]:
                continue
            if gene_filter and kind == "control" and not p["neither_has_gene"]:
                continue
            sel.append(p)
        return sel

    def per_locus(sel):
        d = defaultdict(list)
        for p in sel:
            d[p["locus"]].append(p["differ"])
        return d

    def one_per(sel, tag, key="locus"):
        d = defaultdict(list)
        for p in sel:
            d[p[key]].append(p)
        chosen = []
        for name in sorted(d):
            rng = random.Random(f"cc228:pair:{tag}:{key}:{name}")
            chosen.append(rng.choice(d[name]))
        return chosen

    for label, kw in (("mean length 18+", {}), ("mean length 18-36", dict(max_len=36)),
                      ("mean length 18-36, AAG only", dict(max_len=36, units=("AAG",))),
                      ("mean length 18+, AAG only", dict(units=("AAG",))),
                      ("mean length 20+", dict(min_len=20)),
                      ("mean length 22-36", dict(min_len=22, max_len=36)),
                      ("mean length 18+, any genome of the species", dict(gene_filter=False))):
        for band in bands:
            cells, cells_sp = {}, {}
            for kind in kinds:
                if kind == "near, other" and kw.get("units"):
                    continue
                sel = pick(kind, band, **kw)
                loci = per_locus(sel)
                one = one_per(sel, label + band)
                one_sp = one_per(sel, label + band, "species")
                share = sum(sum(v) / len(v) for v in loci.values()) / len(loci) if loci else ""
                cells[kind] = (sum(p["differ"] for p in one), len(one))
                cells_sp[kind] = (sum(p["differ"] for p in one_sp), len(one_sp))
                out.append([label, band, kind, len(sel), sum(p["differ"] for p in sel), len(loci),
                            sum(p["differ"] for p in one),
                            "" if share == "" else round(share, 3),
                            len(one_sp), sum(p["differ"] for p in one_sp), "", "", "", ""])
            for a, b in (("near, half-site", "near, other"), ("near, half-site", "control"),
                         ("near, half-site", "far")):
                for unit, table in (("locus", cells), ("species", cells_sp)):
                    if a in table and b in table and table[a][1] and table[b][1]:
                        (x, n), (y, m) = table[a], table[b]
                        o, lo95, hi95, pval = odds_ratio(x, n - x, y, m - y)
                        out.append([label, band, f"{a} vs {b} (one pair per {unit})", "", "", "", "", "",
                                    "", "", round(o, 2), round(lo95, 2), round(hi95, 2), "%.3g" % pval])
    with open(prefix + "_strain_summary.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(["lengths", "flank_mismatches", "kind", "pairs", "pairs_differing", "loci",
                            "loci_whose_one_random_pair_differs", "mean_share_differing_per_locus",
                            "species", "species_whose_one_random_pair_differs",
                            "odds_ratio", "ci_low", "ci_high", "fisher_p"]) + "\n")
        for row in out:
            fh.write("\t".join(str(x) for x in row) + "\n")
    print(len(by_locus), "loci with usable copies;", len(pairs), "pairs")
    for row in out:
        if row[0] == "mean length 18+" and row[1] in ("0", "1-9") and row[3] != "":
            print("  ", row[1], "|", row[2], "| pairs", row[3], "differ", row[4], "| loci", row[5],
                  "one-pair differ", row[6], "| mean share", row[7])


if __name__ == "__main__":
    main()
