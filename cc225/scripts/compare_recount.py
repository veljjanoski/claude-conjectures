"""Compare the main tables with the counts of the independent second program
(recount_independent.py, written from recount_spec.md without sight of the
main scripts), key by key and genome by genome.

Writes RESULTS/<tag>_recount_comparison.txt and exits with status 1 if any
count differs.

Usage:
    python -I compare_recount.py RESULTS_DIR TAG
"""
import csv
import sys
from pathlib import Path

QUADS = ("dn_same", "dn_anti", "up_same", "up_anti")


def read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    results, tag = Path(sys.argv[1]), sys.argv[2]
    mine = {}
    genomes = read(results / f"{tag}_genomes.tsv")
    mine["genomes"] = len(genomes)
    for key, col in (("repeats", "repeats"), ("repeats_marine", "repeats_marine"), ("repeats_chryseo", "repeats_chryseo"),
                     ("arrays", "arrays"), ("repeats_in_arrays", "repeats_in_arrays")):
        mine[key] = sum(int(g[col]) for g in genomes)
    mine["genomes_with_arrays"] = sum(int(g["arrays"]) > 0 for g in genomes)

    groups = {(r["accession"], r["gene"]): r for r in read(results / f"{tag}_ssr_groups.tsv")}
    loci = [r for r in read(results / f"{tag}_ssr.tsv") if r["intact"] == "1" and r["complete_flanks"] == "1"]
    for name, keep in (("all", lambda g: True), ("assoc", lambda g: g["array_associated"] == "1"),
                       ("notassoc", lambda g: g["array_associated"] == "0")):
        sel = [r for r in loci if keep(groups[(r["accession"], r["gene"])])]
        mine[f"loci_{name}"] = len(sel)
        for q in QUADS:
            mine[f"{q}_{name}"] = sum(int(r[q + "_marine"]) + int(r[q + "_chryseo"]) for r in sel)

    arrays = read(results / f"{tag}_arrays.tsv")
    assessed = [a for a in arrays if a["assessed_10kb"] == "1"]
    mine["arrays_assessed"] = len(assessed)
    mine["arrays_assessed_with_gene_upstream"] = sum(
        any(item.split(":")[3] == "intact" for item in a["ssr_genes_within_10kb_upstream"].split(";") if item)
        for a in assessed)

    half = read(results / f"{tag}_halfsite_loci.tsv")
    for name, test in (("assoc_marine", lambda g: g == "array-associated SSR groups, marine"),
                       ("assoc_chryseo", lambda g: g == "array-associated SSR groups, chryseo"),
                       ("assoc_other", lambda g: g == "array-associated SSR groups, other"),
                       ("notassoc", lambda g: g.startswith("other intact SSR genes"))):
        sel = [r for r in half if test(r["group"])]
        mine[f"halfsite_genes_{name}"] = len(sel)
        for c in ("marine", "chryseo"):
            mine[f"halfsite_{c}_{name}"] = sum(r[f"{c}_mismatches"] != "" and int(r[f"{c}_mismatches"]) <= 3 for r in sel)

    cass = {r["anchor_set"]: r for r in read(results / f"{tag}_cassette_summary.tsv")}
    for name, row in (("marine_all", "marine repeats, all"),
                      ("marine_arrays_no_next", "marine repeats in arrays, no further repeat within 320 after the AT")):
        c = cass[row]
        for key, col in (("anchors", "unique_usable_anchors"), ("families2", "families_with_2plus_anchors"),
                         ("families_pair", "families_with_a_pair"), ("pairs", "qualifying_pairs"),
                         ("first_equal_before", "first_pair_equal_before"),
                         ("first_compared_before", "first_pair_compared_before"),
                         ("first_equal_after", "first_pair_equal_after"),
                         ("first_compared_after", "first_pair_compared_after")):
            mine[f"{key}_{name}"] = int(c[col])

    theirs = {r["key"]: int(r["value"]) for r in read(results / f"{tag}_recount.tsv")}
    lines, bad = [f"{'count':46}{'main':>10}{'second':>10}"], 0
    for key in mine:
        other = theirs.get(key)
        flag = "" if other == mine[key] else "   DIFFERENT"
        bad += bool(flag)
        lines.append(f"{key:46}{mine[key]:>10}{str(other):>10}{flag}")
    extra = sorted(set(theirs) - set(mine))
    if extra:
        lines.append("keys only in the second program: " + ", ".join(extra))
    second = {r["accession"]: r for r in read(results / f"{tag}_recount_genomes.tsv")}
    cols = ("repeats", "repeats_marine", "repeats_chryseo", "arrays", "repeats_in_arrays")
    differ = [g["accession"] for g in genomes
              if g["accession"] not in second or any(int(g[c]) != int(second[g["accession"]][c]) for c in cols)]
    lines.append(f"genome by genome ({', '.join(cols)}): {len(genomes) - len(differ)} of {len(genomes)} identical"
                 + (f"; different: {', '.join(differ[:20])}" if differ else ""))
    bad += bool(differ)
    lines.append(f"{len(mine)} counts compared, {bad} different" if bad else f"{len(mine)} counts compared, all identical")
    text = "\n".join(lines) + "\n"
    (results / f"{tag}_recount_comparison.txt").write_text(text, encoding="utf-8", newline="\n")
    print(text, end="")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
