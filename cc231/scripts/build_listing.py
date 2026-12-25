"""Build the genome listings from the GTDB R232 tables.

Writes into LISTING_DIR:
  cyano_all.tsv    every genome of class Cyanobacteriia in bac120_taxonomy_r232
                   (accession, gtdb_id, species, genus, family, order, n_in_species, is_rep)
  page_named.tsv   the 16 assemblies the page links, with their GTDB species
  small_set.tsv    trial set: every genome of the species of the page's named
                   assemblies, plus every genome of the two placeholder genera
                   the page names without assemblies (JAAFJU01, JBEAPM01)

Usage:
    python -I build_listing.py GTDB_DIR LISTING_DIR
"""
import collections
import gzip
import sys
from pathlib import Path

PAGE_NAMED = """GCF_032350375.1 GCF_038086985.1 GCA_028330165.1 GCF_028328755.1 GCA_028328865.1
GCF_028330355.1 GCF_028329245.1 GCA_046064075.1 GCA_046063925.1 GCA_021299235.1 GCA_046315335.1
GCA_947457495.1 GCF_013177315.1 GCF_016919485.1 GCF_014695615.1 GCF_039962215.1""".split()
PAGE_GENERA_WITHOUT_ASSEMBLIES = ["g__JAAFJU01", "g__JBEAPM01"]
CLASS = "c__Cyanobacteriia"


def main():
    gtdb, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    reps = set()
    with open(gtdb / "sp_clusters_r232.tsv", encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            reps.add(line.split("\t", 1)[0])
    rows = []
    with gzip.open(gtdb / "bac120_taxonomy_r232.tsv.gz", "rt", encoding="utf-8") as fh:
        for line in fh:
            gid, tax = line.rstrip("\n").split("\t")
            ranks = tax.split(";")
            if ranks[2] != CLASS:
                continue
            rows.append(dict(accession=gid[3:], gtdb_id=gid, species=ranks[6], genus=ranks[5],
                             family=ranks[4], order=ranks[3], is_rep=int(gid in reps)))
    n_in = collections.Counter(r["species"] for r in rows)
    for r in rows:
        r["n_in_species"] = n_in[r["species"]]
    rows.sort(key=lambda r: (r["species"], r["accession"]))
    cols = ["accession", "gtdb_id", "species", "genus", "family", "order", "n_in_species", "is_rep"]

    def write(name, subset):
        with open(out / name, "w", newline="\n", encoding="utf-8") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in subset:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    write("cyano_all.tsv", rows)
    by_acc = {r["accession"]: r for r in rows}
    # a GCF and its GCA twin are the same assembly: match on the digits too
    by_digits = {r["accession"][4:]: r for r in rows}
    named = []
    with open(out / "page_named.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("page_accession\tgtdb_accession\tspecies\tn_in_species\n")
        for acc in PAGE_NAMED:
            r = by_acc.get(acc) or by_digits.get(acc[4:])
            fh.write("\t".join([acc, r["accession"] if r else "not-in-gtdb",
                                r["species"] if r else "", str(r["n_in_species"]) if r else ""]) + "\n")
            if r:
                named.append(r)
    species = {r["species"] for r in named}
    small = [r for r in rows if r["species"] in species or r["genus"] in PAGE_GENERA_WITHOUT_ASSEMBLIES]
    write("small_set.tsv", small)
    print(f"class Cyanobacteriia: {len(rows)} genomes, {len(n_in)} species, "
          f"{sum(1 for v in n_in.values() if v > 1)} species with two or more genomes "
          f"({sum(v for v in n_in.values() if v > 1)} genomes)")
    print(f"page-named assemblies found in GTDB: {len(named)} of {len(PAGE_NAMED)}; small set {len(small)} genomes")


if __name__ == "__main__":
    main()
