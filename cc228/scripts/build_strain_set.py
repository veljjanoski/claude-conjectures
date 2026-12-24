"""List other genomes of the same species, for the length comparison.

Species of interest are those whose representative genome has
  - the gene and a repeat of any unit (15+ letters) within 10 kb of it, or
  - no trace of the gene (control) and an AAG/AAGC repeat (15+) anywhere.
For each, up to MAX (controls, default 12) or MAX_GENE (species with the gene,
default 40) other genomes of its GTDB release 232 species cluster are drawn at
random (fixed seed). A second accession of the representative's own
assembly (GCA/GCF twin) is left out.

Usage:
    python -I build_strain_set.py PREFIX SP_CLUSTERS.tsv OUT.tsv [MAX] [MAX_GENE]
"""
import csv
import random
import sys

TARGET = ("AAG", "AAGC")


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    prefix, clusters_path, out_path = sys.argv[1:4]
    cap = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    cap_gene = int(sys.argv[5]) if len(sys.argv) > 5 else 40
    role = {}
    for g in read(prefix + "_genomes.tsv"):
        role[g["accession"]] = "gene" if int(g["copies_main"]) > 0 else \
            "control" if int(g["copies_loose"]) == 0 else "fragment"
    wanted = {}
    for r in read(prefix + "_repeats.tsv"):
        acc = r["accession"]
        if role[acc] == "gene" and r["distance_main"] != "" and int(r["distance_main"]) <= 10000:
            wanted[acc] = "gene"
        elif role[acc] == "control" and r["class"] in TARGET:
            wanted[acc] = "control"
    rows = []
    with open(clusters_path, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rep = f[0][3:]
            if rep not in wanted:
                continue
            number = rep.split("_")[1].split(".")[0]
            members = sorted({m[3:] for m in f[9].split(",") if m} - {rep})
            members = [m for m in members if m.split("_")[1].split(".")[0] != number]
            rng = random.Random("cc228:strains:" + rep)
            limit = cap_gene if wanted[rep] == "gene" else cap
            if len(members) > limit:
                members = sorted(rng.sample(members, limit))
            rows += [(m, "strain", rep, wanted[rep], f[1], str(int(f[8]))) for m in members]
    with open(out_path, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\tset\trepresentative\trole\tgtdb_species\tcluster_size\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    for kind in ("gene", "control"):
        reps = {r[2] for r in rows if r[3] == kind}
        print(f"{kind}: {sum(1 for v in wanted.values() if v == kind)} species of interest, "
              f"{len(reps)} with other genomes, {sum(1 for r in rows if r[3] == kind)} genomes listed")


if __name__ == "__main__":
    main()
