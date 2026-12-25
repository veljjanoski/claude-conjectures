"""Census tables from collect.py's output: genomes, repeats and arrays by
part of the genome list and by lineage, the 14 assemblies the page names,
array sizes, and how many arrays chance alone would give.

Chance control: in every genome the called repeats are put at random places
(uniform over the genome's length, strands kept) N_DRAWS times and arrays are
called again; once with all repeats and once with only the repeats that are
not in an array (the background of look-alikes).

Writes RESULTS/<tag>_census.tsv, _census_named.tsv, _census_chance.tsv.

Usage:
    python -I census_summary.py RESULTS_DIR TAG
"""
import csv
import random
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import repeats as R

NAMED = """GCF_042140175.1 GCF_014610845.1 GCF_050617775.1 GCF_002899895.1
GCF_031846445.1 GCF_047345145.1 GCF_010993815.1 GCF_051669215.1
GCF_965228305.1 GCF_017313105.1 GCF_017313275.1 GCA_947488005.1
GCF_044596045.1 GCF_003075045.1""".split()
PAGE_GENERA = ("Flagellimonas", "Maribacter", "Aquimarina", "Croceitalea", "Chryseobacterium")
N_DRAWS = 100


def read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    results, tag = Path(sys.argv[1]), sys.argv[2]
    genomes = read(results / f"{tag}_genomes.tsv")
    sites = read(results / f"{tag}_sites.tsv")
    arrays = read(results / f"{tag}_arrays.tsv")
    arr_by = defaultdict(list)
    for a in arrays:
        arr_by[a["accession"]].append(a)

    def kind(a):
        m, c = int(a["marine"]), int(a["chryseo"])
        return "marine" if c == 0 else ("chryseo" if m == 0 else "mixed")

    rows = []

    def add(label, sel):
        accs = {g["accession"] for g in sel}
        arr = [a for acc in accs for a in arr_by.get(acc, [])]
        k = Counter(kind(a) for a in arr)
        rows.append([label, len(sel), sum(int(g["arrays"]) > 0 for g in sel), len(arr),
                     k["marine"], k["chryseo"], k["mixed"],
                     sum(int(g["repeats"]) for g in sel), sum(int(g["repeats_in_arrays"]) for g in sel),
                     sum(int(g["repeats_marine"]) for g in sel), sum(int(g["repeats_chryseo"]) for g in sel)])

    add("all genomes", genomes)
    for s in sorted({g["set"] for g in genomes}):
        add(f"list part: {s}", [g for g in genomes if g["set"] == s])
    add("NCBI assemblies flagged atypical", [g for g in genomes if g["ncbi_atypical"] == "1"])
    for f in sorted({g["family"] for g in genomes}):
        sel = [g for g in genomes if g["family"] == f]
        if len(sel) >= 20 or any(int(g["arrays"]) for g in sel):
            add(f"family: {f}", sel)
    for pg in PAGE_GENERA:
        add(f"genus: {pg} (GTDB's split genera included)", [g for g in genomes if g["genus"].split("_")[0] == pg])
    add("all other genera", [g for g in genomes if g["genus"].split("_")[0] not in PAGE_GENERA])
    by_genus = Counter(g["genus"] for g in genomes if int(g["arrays"]) > 0 and g["genus"].split("_")[0] not in PAGE_GENERA)
    for genus, _ in sorted(by_genus.items(), key=lambda kv: (-kv[1], kv[0]))[:15]:
        add(f"other genus with arrays: {genus}", [g for g in genomes if g["genus"] == genus])
    sizes = sorted(int(a["repeats"]) for a in arrays)
    in_arr = [s for s in sites if s["array"] != "0"]
    out_arr = [s for s in sites if s["array"] == "0"]
    with open(results / f"{tag}_census.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("genomes_counted\tgenomes\tgenomes_with_arrays\tarrays\tarrays_marine_only\tarrays_chryseo_only\t"
                 "arrays_mixed\trepeats\trepeats_in_arrays\trepeats_marine\trepeats_chryseo\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    extra = [
        ("repeats per array, median", statistics.median(sizes) if sizes else "NA"),
        ("repeats per array, largest", sizes[-1] if sizes else "NA"),
        ("arrays with 10 or more repeats", sum(s >= 10 for s in sizes)),
        ("repeats in arrays", len(in_arr)),
        ("  of which between predicted genes", sum(s["intergenic"] == "1" for s in in_arr)),
        ("  of which exact match / 1 / 2 mismatches", "/".join(str(sum(s["mismatches"] == m for s in in_arr)) for m in "012")),
        ("repeats not in arrays", len(out_arr)),
        ("  of which between predicted genes", sum(s["intergenic"] == "1" for s in out_arr)),
        ("  of which exact match / 1 / 2 mismatches", "/".join(str(sum(s["mismatches"] == m for s in out_arr)) for m in "012")),
        ("repeats not in arrays per genome, median", statistics.median(
            int(g["repeats"]) - int(g["repeats_in_arrays"]) for g in genomes)),
        ("overlapping matches dropped", sum(int(g["dropped_overlaps"]) for g in genomes)),
    ]
    by_acc = {g["accession"]: g for g in genomes}
    with open(results / f"{tag}_census_named.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("item\tvalue\n")
        for k, v in extra:
            fh.write(f"{k}\t{v}\n")
        got = [a for a in NAMED if a in by_acc]
        fh.write(f"page-named assemblies scanned\t{len(got)}\n")
        fh.write(f"page-named assemblies with an array\t{sum(int(by_acc[a]['arrays']) > 0 for a in got)}\n")
        for a in got:
            big = max((int(x["repeats"]) for x in arr_by.get(a, [])), default=0)
            fh.write(f"  {a} arrays / largest\t{by_acc[a]['arrays']} / {big}\n")

    # chance control
    site_by = defaultdict(list)
    for s in sites:
        site_by[s["accession"]].append(s)
    rng = random.Random("cc225:chance")
    res = {"all repeats put at random places": [], "only the repeats outside arrays put at random places": []}
    for draw in range(N_DRAWS):
        tot = {k: [0, 0] for k in res}
        for g in genomes:
            L = int(g["total_length"])
            ss = site_by.get(g["accession"], [])
            for key, sel in (("all repeats put at random places", ss),
                             ("only the repeats outside arrays put at random places", [s for s in ss if s["array"] == "0"])):
                if len(sel) < 3:
                    continue
                fake = [(rng.randrange(L), s["strand"], 0, 0, "AT") for s in sel]
                n = len(R.call_arrays(fake))
                tot[key][0] += n
                tot[key][1] += n > 0
        for k in res:
            res[k].append(tuple(tot[k]))
    with open(results / f"{tag}_census_chance.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("control\tdraws\tarrays_mean\tarrays_max\tgenomes_with_arrays_mean\tgenomes_with_arrays_max\n")
        for k, v in res.items():
            fh.write(f"{k}\t{N_DRAWS}\t{statistics.mean(x[0] for x in v):.1f}\t{max(x[0] for x in v)}\t"
                     f"{statistics.mean(x[1] for x in v):.1f}\t{max(x[1] for x in v)}\n")
        fh.write(f"observed\t\t{len(arrays)}\t\t{sum(int(g['arrays']) > 0 for g in genomes)}\t\n")
    for r in rows[:6]:
        print(*r)


if __name__ == "__main__":
    main()
