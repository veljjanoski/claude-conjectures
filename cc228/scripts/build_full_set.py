"""Choose the genomes of the main analysis from the census.

gene      every GTDB release 232 species representative with at least one
          protein passing the "main" rule in the census
fragment  representatives whose best protein passes only the "loose" rule
control   relatives with no protein passing even the loose rule: for a family
          with g gene genomes, up to PER*g representatives of that family drawn
          at random (fixed seed); if the family has too few, the rest are drawn
          from other families of the same order (set "control-order").

Only genomes of the domain Bacteria are listed (the page's counts are of
bacterial genomes). The draw runs over all families in sorted order and
genomes outside Bacteria are then left out; the census tables keep them.

The page says only that its controls came "from the same taxonomic families or
orders" (2,057 for 165 genomes, about 12 each; PER defaults to 12).

Usage:
    python -I build_full_set.py CENSUS_HITS.tsv CENSUS_GENOMES.tsv SP_CLUSTERS.tsv OUT.tsv [PER]
"""
import csv
import os
import random
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genedef  # noqa: E402

ORDER = ("strict", "main", "loose")


def read_reps(path):
    reps = {}
    with open(path, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 3)
            reps[f[0][3:]] = (f[2], f[1])
    return reps


def main():
    hits_path, genomes_path, clusters_path, out_path = sys.argv[1:5]
    per = int(sys.argv[5]) if len(sys.argv) > 5 else 12
    reps = read_reps(clusters_path)
    with open(genomes_path) as fh:
        next(fh)
        seen = {line.split("\t")[0] for line in fh}
    best, copies = {}, Counter()
    csv.field_size_limit(1 << 30)
    with open(hits_path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rule = genedef.best_rule(row)
            if not rule:
                continue
            acc = row["accession"]
            if acc not in best or ORDER.index(rule) < ORDER.index(best[acc]):
                best[acc] = rule
            if rule != "loose":
                copies[acc] += 1
    missing = sorted(set(best) - set(reps))
    if missing:
        print(len(missing), "census genomes are not in the species table:", missing[:5])
    gene = sorted(a for a, r in best.items() if r != "loose" and a in reps)
    fragment = sorted(a for a, r in best.items() if r == "loose" and a in reps)
    free = defaultdict(list)                       # family -> gene-less representatives
    for acc in sorted(reps):
        if acc in seen and acc not in best:
            free[tuple(reps[acc][0].split(";")[:5])].append(acc)
    rng = random.Random("cc228:controls")
    per_family = Counter(tuple(reps[a][0].split(";")[:5]) for a in gene)
    rows = [(a, "gene", best[a], copies[a]) for a in gene]
    rows += [(a, "fragment", "loose", 0) for a in fragment]
    chosen = set()
    shortfall = Counter()
    for fam in sorted(per_family):
        want = per * per_family[fam]
        pool = free.get(fam, [])
        take = sorted(rng.sample(pool, min(want, len(pool))))
        chosen.update(take)
        rows += [(a, "control-family", "", 0) for a in take]
        if len(take) < want:
            shortfall[fam[:4]] += want - len(take)
    for order in sorted(shortfall):
        pool = [a for fam, accs in sorted(free.items()) if fam[:4] == order and fam not in per_family
                for a in accs if a not in chosen]
        take = sorted(rng.sample(pool, min(shortfall[order], len(pool))))
        chosen.update(take)
        rows += [(a, "control-order", "", 0) for a in take]
    dropped = Counter(r[1] for r in rows if not reps[r[0]][0].startswith("d__Bacteria"))
    rows = [r for r in rows if reps[r[0]][0].startswith("d__Bacteria")]
    if dropped:
        print("  left out, not Bacteria:", dict(dropped))
    with open(out_path, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\tset\tcensus_rule\tcensus_copies\tgtdb_taxonomy\tgtdb_species\n")
        for acc, kind, rule, n in rows:
            fh.write("\t".join([acc, kind, rule, str(n), reps[acc][0], reps[acc][1]]) + "\n")
    print(len(seen), "genomes in the census;", len(reps), "representatives in the species table")
    for kind, n in sorted(Counter(r[1] for r in rows).items()):
        print(f"  {kind}: {n}")
    fams = {tuple(reps[r[0]][0].split(";")[:5]) for r in rows if r[1] == "gene"}
    print("  families with the gene:", len(fams), "; phyla:", len({f[1] for f in fams}))


if __name__ == "__main__":
    main()
