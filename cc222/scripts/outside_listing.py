"""List the comparison genomes outside SAR11.

Most SAR11 genomes with an insert come from one single-cell project
(PRJEB33281), whose assemblies have accessions GCA_9025... and GCA_9026....
This script lists every GTDB release 232 genome with such an accession in
two other groups of small ocean bacteria,

    HIMB59            the order HIMB59 (once counted as part of SAR11)
    Prochlorococcus   the genus Prochlorococcus_A

and adds one complete genome of each group, whose predicted proteins serve
as the queries for that group (as HTCC1062 does for SAR11).

Writes OUT_DIR/outside_set.tsv (all, for fetch_genomes.py) and
OUT_DIR/outside_<group>.tsv (one list per group, for scan_genomes.py).

Usage:
    python -I outside_listing.py TAXONOMY.tsv.gz OUT_DIR
"""
import csv
import gzip
import sys
from pathlib import Path

REFERENCES = [("GCA_000299115.1", "HIMB59", "reference", "", "g__HIMB59", "s__HIMB59 sp000299115"),
              ("GCF_000015645.1", "Prochlorococcus", "reference", "", "g__Prochlorococcus_A",
               "s__Prochlorococcus_A marinus_O")]
COLS = ["accession", "group", "role", "gtdb_family", "gtdb_genus", "gtdb_species", "faa"]


def main():
    taxonomy, out_dir = sys.argv[1], Path(sys.argv[2])
    rows = []
    with gzip.open(taxonomy, "rt") as fh:
        for line in fh:
            acc, tax = line.rstrip("\n").split("\t")
            a, t = acc[3:], tax.split(";")
            if not (a.startswith("GCA_9025") or a.startswith("GCA_9026")):
                continue
            if t[3] == "o__HIMB59":
                rows.append((a, "HIMB59", "outside", t[4], t[5], t[6]))
            if t[5] == "g__Prochlorococcus_A":
                rows.append((a, "Prochlorococcus", "outside", t[4], t[5], t[6]))
    rows = sorted(rows) + REFERENCES[::-1]
    rows = [dict(zip(COLS, r + ("1" if r[2] == "reference" else "",))) for r in rows]
    with open(out_dir / "outside_set.tsv", "w", newline="\n", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for grp in ("HIMB59", "Prochlorococcus"):
        sel = [r for r in rows if r["group"] == grp]
        with open(out_dir / f"outside_{grp}.tsv", "w", newline="\n", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, COLS + ["page_named"], delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(dict(r, page_named="0") for r in sel)
        print(grp, len(sel))


if __name__ == "__main__":
    main()
