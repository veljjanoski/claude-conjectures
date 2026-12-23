"""Write the genome lists of this re-run from GTDB release 232.

Input: GTDB's sp_clusters_r232.tsv (one row per species: its representative
genome, its taxonomy and every genome assigned to it).

Outputs in OUT_DIR:
  scan_set.tsv       every species representative of the orders Bacteroidales
                     and RFP12. The page scored "all 9,112 Bacteroidales and
                     RFP12 genomes" of a 197,466-genome collection; release 232
                     has 199,923 species, 9,123 of them in these two orders, so
                     the page's set is read here as the species representatives.
  outside_set.tsv    comparison genomes outside the two orders, drawn at random
                     with a fixed seed from the bacterial species representatives:
                     N_OUTSIDE from all other bacteria, N_SISTER from the other
                     orders of the phylum Bacteroidota. (The page's comparison
                     genomes were "the 1,510 most strongly periodic others" of
                     the whole collection, which cannot be re-drawn without
                     scanning all 197,466.)
  species_sets.tsv   for each of the page's 17 "periodic" and 4 "nonperiodic"
                     species: the page's reference genome plus the other genomes
                     GTDB assigns to that species, at most MAX_PER_SPECIES in
                     all, drawn at random with a fixed seed when there are more.
                     The page says only "7-60 genomes each".

Usage:
    python -I build_listing.py SP_CLUSTERS.tsv PAGE_NAMED.tsv OUT_DIR
"""
import csv
import random
import sys
from pathlib import Path

SEED = 237
N_OUTSIDE = 1000
N_SISTER = 500
MAX_PER_SPECIES = 60
ORDERS = ("o__Bacteroidales", "o__RFP12")


def main():
    clusters, named, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    csv.field_size_limit(10 ** 9)
    rows = []
    with open(clusters, encoding="utf-8", newline="") as fh:
        r = csv.reader(fh, delimiter="\t")
        next(r)
        for x in r:
            tax = x[2].split(";")
            rows.append({"accession": x[0][3:], "species": x[1][3:], "tax": tax,
                         "members": [g[3:] for g in x[9].split(",")]})
    head = "accession\tgroup\tphylum\torder\tfamily\tgenus\tspecies\n"

    def line(row, group):
        t = row["tax"]
        return "\t".join([row["accession"], group, t[1][3:], t[3][3:], t[4][3:], t[5][3:],
                          row["species"]]) + "\n"

    scan = [x for x in rows if x["tax"][0] == "d__Bacteria" and x["tax"][3] in ORDERS]
    scan.sort(key=lambda x: x["accession"])
    with open(out / "scan_set.tsv", "w", newline="\n") as fh:
        fh.write(head)
        for x in scan:
            fh.write(line(x, x["tax"][3][3:]))

    rng = random.Random(SEED)
    others = sorted((x for x in rows if x["tax"][0] == "d__Bacteria" and x["tax"][3] not in ORDERS),
                    key=lambda x: x["accession"])
    sister_pool = [x for x in others if x["tax"][1] == "p__Bacteroidota"]
    outside = rng.sample(others, N_OUTSIDE)
    taken = {x["accession"] for x in outside}
    sister = rng.sample([x for x in sister_pool if x["accession"] not in taken], N_SISTER)
    with open(out / "outside_set.tsv", "w", newline="\n") as fh:
        fh.write(head)
        for x in sorted(outside, key=lambda x: x["accession"]):
            fh.write(line(x, "outside_random"))
        for x in sorted(sister, key=lambda x: x["accession"]):
            fh.write(line(x, "other_Bacteroidota_random"))

    by_member = {}
    for x in scan:
        for g in x["members"]:
            by_member[g] = x
    n_sets = 0
    with open(named, newline="") as fh, open(out / "species_sets.tsv", "w", newline="\n") as oh:
        oh.write("accession\tspecies\trole\tis_reference\tgff\tcluster_size\n")
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["role"] not in ("page_periodic_reference", "page_nonperiodic_control"):
                continue
            ref = row["accession"]
            cl = by_member[ref]
            rest = sorted(g for g in cl["members"] if g != ref)
            if len(rest) > MAX_PER_SPECIES - 1:
                rest = sorted(rng.sample(rest, MAX_PER_SPECIES - 1))
            role = "periodic" if row["role"] == "page_periodic_reference" else "nonperiodic"
            oh.write(f"{ref}\t{cl['species']}\t{role}\t1\t1\t{len(cl['members'])}\n")
            for g in rest:
                oh.write(f"{g}\t{cl['species']}\t{role}\t0\t0\t{len(cl['members'])}\n")
            n_sets += 1
    print(f"scan_set.tsv: {len(scan)} genomes "
          f"({sum(x['tax'][3] == ORDERS[0] for x in scan)} Bacteroidales, "
          f"{sum(x['tax'][3] == ORDERS[1] for x in scan)} RFP12)")
    print(f"outside_set.tsv: {len(outside)} random outside, {len(sister)} other Bacteroidota")
    print(f"species_sets.tsv: {n_sets} species")


if __name__ == "__main__":
    main()
