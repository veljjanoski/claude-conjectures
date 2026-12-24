"""Write the small trial set: the page's five seed genomes plus GTDB release
232 species representatives from the seeds' five families.

All representatives of the two small families (Sulfuriferulaceae,
Erginobacteraceae) and 15 drawn at random (fixed seed) from each of the three
large ones.

Usage:
    python -I build_small_set.py SP_CLUSTERS.tsv OUT.tsv
"""
import random
import sys

SEEDS = {
    "GCF_000145255.1": "NC_014394.1",
    "GCF_009938015.1": "NZ_AP021884.1",
    "GCF_003355515.1": "NZ_CP031367.1",
    "GCF_051122455.1": "NZ_CP168939.1",
    "GCA_030765805.1": "JAVCDH010000003.1",
}
ALL_OF = ("f__Sulfuriferulaceae", "f__Erginobacteraceae")
SAMPLE_OF = ("f__Gallionellaceae", "f__Rhodocyclaceae", "f__Arcobacteraceae")
PER_FAMILY = 15


def read_reps(path):
    """accession -> (taxonomy down to genus, species) for bacterial representatives."""
    reps = {}
    with open(path, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 3)
            if f[2].startswith("d__Bacteria"):
                reps[f[0][3:]] = (f[2], f[1])
    return reps


def main():
    reps = read_reps(sys.argv[1])
    rng = random.Random("cc228:small")
    rows = []
    for acc, record in SEEDS.items():
        rows.append((acc, "seed:" + record) + reps[acc])
    by_family = {}
    for acc in sorted(reps):
        fam = reps[acc][0].split(";")[4]
        if acc not in SEEDS:
            by_family.setdefault(fam, []).append(acc)
    for fam in ALL_OF:
        rows += [(a, "family-all") + reps[a] for a in by_family[fam]]
    for fam in SAMPLE_OF:
        rows += [(a, "family-sample") + reps[a] for a in sorted(rng.sample(by_family[fam], PER_FAMILY))]
    with open(sys.argv[2], "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\tset\tgtdb_taxonomy\tgtdb_species\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print(len(rows), "genomes")


if __name__ == "__main__":
    main()
