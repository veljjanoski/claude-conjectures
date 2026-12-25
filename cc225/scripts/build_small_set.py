"""Write the small trial set: the 14 assemblies the page names as carrying
arrays, plus 40 GTDB release 232 species representatives of the order
Flavobacteriales drawn at random with a fixed seed (20 from the five genera
the page names, 20 from all other genera).

Usage:
    python -I build_small_set.py SP_CLUSTERS.tsv TAXONOMY.tsv.gz OUT.tsv
"""
import gzip
import random
import sys

NAMED = """GCF_042140175.1 GCF_014610845.1 GCF_050617775.1 GCF_002899895.1
GCF_031846445.1 GCF_047345145.1 GCF_010993815.1 GCF_051669215.1
GCF_965228305.1 GCF_017313105.1 GCF_017313275.1 GCA_947488005.1
GCF_044596045.1 GCF_003075045.1""".split()
GENERA = ("Flagellimonas", "Maribacter", "Aquimarina", "Croceitalea", "Chryseobacterium")


def page_genus(taxonomy):
    """The page's genus name for a GTDB genus (GTDB splits some: Maribacter_A ...)."""
    genus = taxonomy.split(";g__")[1].split(";")[0]
    base = genus.split("_")[0]
    return base if base in GENERA else ""


def main():
    clusters, taxonomy, out = sys.argv[1:4]
    tax = {}
    with gzip.open(taxonomy, "rt", encoding="utf-8") as fh:
        for line in fh:
            acc, t = line.rstrip("\n").split("\t")
            if ";o__Flavobacteriales;" in t:
                tax[acc[3:]] = t
    reps = {}
    with open(clusters, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 3)
            if ";o__Flavobacteriales;" in f[2] + ";":
                reps[f[0][3:]] = f[2] + ";" + f[1]
    rng = random.Random("cc225:small")
    named_genus = sorted(a for a in reps if page_genus(reps[a]) and a not in NAMED)
    other = sorted(a for a in reps if not page_genus(reps[a]) and a not in NAMED)
    rows = [(a, "page-named", tax.get(a, "not-in-GTDB-r232")) for a in NAMED]
    rows += [(a, "random-named-genus", reps[a]) for a in sorted(rng.sample(named_genus, 20))]
    rows += [(a, "random-other-genus", reps[a]) for a in sorted(rng.sample(other, 20))]
    with open(out, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\tset\tgtdb_taxonomy\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print(len(rows), "genomes;", sum(r[2] == "not-in-GTDB-r232" for r in rows), "named ones not in GTDB r232")


if __name__ == "__main__":
    main()
