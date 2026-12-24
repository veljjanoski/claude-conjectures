"""Build the genome lists for the re-run of Claude Conjecture #222.

Reads two GTDB release 232 tables and the hand-made list of the genomes the
page names, and writes into OUT_DIR:

    sar11_reps.tsv   the species representatives of order Pelagibacterales
                     (the page: "1,303 Pelagibacterales (SAR11) representatives")
    sar11_all.tsv    every Pelagibacterales genome in GTDB (representatives
                     and the genomes clustered with them)
    small_set.tsv    the reference genome, the genomes the page names and
                     SMALL_N other representatives drawn with a fixed seed

Columns: accession, role, is_rep, page_named, gtdb_species, gtdb_family,
gtdb_genus, faa (1 = also fetch the protein file).

Usage:
    python -I build_listing.py SP_CLUSTERS.tsv TAXONOMY.tsv.gz PAGE_NAMED.tsv OUT_DIR
"""
import csv
import gzip
import random
import sys
from pathlib import Path

ORDER = "o__Pelagibacterales"
REFERENCE = "GCF_000012345.1"
SMALL_N = 40
SEED = 222

COLS = ["accession", "role", "is_rep", "page_named", "gtdb_species",
        "gtdb_family", "gtdb_genus", "faa"]


def strip_prefix(gtdb_id):
    """RS_GCF_000012345.1 -> GCF_000012345.1"""
    return gtdb_id.split("_", 1)[1]


def read_clusters(path):
    """accession -> (species, taxonomy string, representative accession) for
    every genome of the order, representatives included."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_rep, i_sp, i_tax, i_mem = (header.index(c) for c in (
            "Representative genome", "GTDB species", "GTDB taxonomy", "Clustered genomes"))
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if ORDER not in p[i_tax].split(";"):
                continue
            rep = strip_prefix(p[i_rep])
            members = {strip_prefix(m) for m in p[i_mem].split(",") if m}
            members.add(rep)
            for acc in members:
                out[acc] = (p[i_sp], p[i_tax], rep)
    return out


def read_taxonomy(path):
    """accession -> taxonomy string, from the per-genome taxonomy table (used
    as a cross-check of the cluster table)."""
    out = {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            gid, tax = line.rstrip("\n").split("\t")
            if ORDER in tax.split(";"):
                out[strip_prefix(gid)] = tax
    return out


def rank(tax, prefix):
    return next((t for t in tax.split(";") if t.startswith(prefix)), "")


def main():
    clusters_path, tax_path, named_path, out_dir = sys.argv[1:5]
    out_dir = Path(out_dir)
    genomes = read_clusters(clusters_path)
    tax = read_taxonomy(tax_path)
    if set(genomes) != set(tax):
        sys.exit(f"cluster table ({len(genomes)}) and taxonomy table ({len(tax)}) disagree")
    with open(named_path, newline="", encoding="utf-8") as fh:
        named = {r["accession"]: r["role"] for r in csv.DictReader(fh, delimiter="\t")}

    def row(acc, role):
        sp, t, rep = genomes[acc]
        return [acc, role, int(rep == acc), int(acc in named), sp,
                rank(t, "f__"), rank(t, "g__"), int(acc == REFERENCE)]

    def role_of(acc):
        return named.get(acc, "other")

    reps = sorted(a for a, v in genomes.items() if v[2] == a)
    everything = sorted(genomes)
    missing = sorted(a for a in named if a not in genomes)
    if missing:
        sys.exit("named genomes not in GTDB's Pelagibacterales: " + ", ".join(missing))

    rng = random.Random(SEED)
    others = rng.sample([a for a in reps if a not in named], SMALL_N)
    small = sorted(named) + sorted(others)

    for name, accs in (("sar11_reps.tsv", reps), ("sar11_all.tsv", everything),
                       ("small_set.tsv", small)):
        with open(out_dir / name, "w", newline="\n", encoding="utf-8") as fh:
            fh.write("\t".join(COLS) + "\n")
            for acc in accs:
                fh.write("\t".join(str(x) for x in row(acc, role_of(acc))) + "\n")
        print(f"{name}: {len(accs)} genomes")


if __name__ == "__main__":
    main()
