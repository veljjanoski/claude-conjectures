"""Write the full genome list. The page does not publish its list; it says
"GTDB release 232 representatives and further NCBI assemblies of the same
genera". This re-run fixes its own rule, in three parts:

  gtdb-rep     every GTDB r232 species representative of the order
               Flavobacteriales (one genome per species);
  gtdb-genus   every other GTDB r232 genome whose GTDB genus is Flagellimonas,
               Maribacter, Aquimarina, Croceitalea or Chryseobacterium
               (GTDB's split genera such as Maribacter_A included);
  ncbi-genus   every assembly in the saved NCBI listing of those genera
               (list_ncbi_assemblies.py) that is not in GTDB r232 under any
               version or prefix; the RefSeq copy (GCF) when there is one.

Usage:
    python -I build_full_set.py SP_CLUSTERS.tsv TAXONOMY.tsv.gz NCBI_LISTING.tsv OUT.tsv
"""
import csv
import gzip
import sys

GENERA = ("Flagellimonas", "Maribacter", "Aquimarina", "Croceitalea", "Chryseobacterium")


def number(acc):
    return acc.split("_")[1].split(".")[0]


def page_genus(taxonomy):
    genus = taxonomy.split(";g__")[1].split(";")[0]
    base = genus.split("_")[0]
    return base if base in GENERA else ""


def main():
    clusters, taxonomy, ncbi, out = sys.argv[1:5]
    reps = set()
    with open(clusters, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 3)
            if ";o__Flavobacteriales;" in f[2] + ";":
                reps.add(f[0][3:])
    rows, in_gtdb = [], set()
    with gzip.open(taxonomy, "rt", encoding="utf-8") as fh:
        for line in fh:
            acc, tax = line.rstrip("\n").split("\t")
            acc = acc[3:]
            in_gtdb.add(number(acc))
            if ";o__Flavobacteriales;" not in tax:
                continue
            if acc in reps:
                rows.append((acc, "gtdb-rep", tax, ""))
            elif page_genus(tax):
                rows.append((acc, "gtdb-genus", tax, ""))
    assert len([r for r in rows if r[1] == "gtdb-rep"]) == len(reps)
    best = {}
    with open(ncbi, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            n = number(r["accession"])
            if n in in_gtdb or r["status"] != "current":
                continue
            if n not in best or r["accession"].startswith("GCF"):
                best[n] = r
    for n in sorted(best):
        r = best[n]
        note = "atypical: " + r["atypical"] if r["atypical"] else ""
        rows.append((r["accession"], "ncbi-genus", "NCBI: " + r["organism"], note))
    rows.sort()
    with open(out, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\tset\ttaxonomy\tnote\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    for part in ("gtdb-rep", "gtdb-genus", "ncbi-genus"):
        print(part, sum(r[1] == part for r in rows))
    print(len(rows), "genomes")


if __name__ == "__main__":
    main()
