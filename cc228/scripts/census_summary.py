"""Summarise the gene census (census_stream.py) in two small tables.

Usage:
    python -I census_summary.py CENSUS_HITS.tsv CENSUS_GENOMES.tsv TAXONOMY.tsv.gz OUT_PREFIX
Writes
  OUT_PREFIX_census_candidates.tsv  every protein passing the loose rule, with
                                    its scores, rule and GTDB taxonomy
  OUT_PREFIX_census_scores.tsv      counts of proteins by the scores of the two
                                    family profiles (proteins with a real
                                    sigma-54 activator or core-binding domain
                                    left out), to show where the rules cut
  OUT_PREFIX_census_summary.tsv     genomes scanned and genomes per rule
"""
import csv
import gzip
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genedef  # noqa: E402

BINS = [0, 10, 15, 25, 40, 60, 100, 150]


def bin_of(x):
    label = "none"                      # below 10: not reported by the search
    for b in BINS[1:]:
        if x >= b:
            label = f"{b}+"
    return label


def main():
    hits, genomes, taxonomy, prefix = sys.argv[1:5]
    csv.field_size_limit(1 << 30)
    tax = {}
    with gzip.open(taxonomy, "rt") as fh:
        for line in fh:
            a, t = line.rstrip("\n").split("\t")
            tax[a[3:]] = t
    with open(genomes) as fh:
        n_genomes = sum(1 for _ in fh) - 1
    cells = Counter()
    best = {}
    rank = {"strict": 3, "main": 2, "loose": 1}
    n_candidates = 0
    with open(hits, newline="") as fh, \
            open(prefix + "_census_candidates.tsv", "w", newline="\n") as out:
        reader = csv.DictReader(fh, delimiter="\t")
        cols = [c for c in reader.fieldnames if c != "sequence"]
        out.write("\t".join(cols + ["rule", "gtdb_taxonomy", "sequence"]) + "\n")
        for r in reader:
            f = lambda k: float(r[k]) if r[k] else 0.0  # noqa: E731
            if f("Sigma54_AID_score") < 23.8 and f("Sigma54_CBD_score") < 22.9:
                cells[(bin_of(f("cc228_nuc_score")), bin_of(f("cc228_dbd_score")))] += 1
            rule = genedef.best_rule(r)
            if rule:
                n_candidates += 1
                acc = r["accession"]
                if rank[rule] > rank.get(best.get(acc), 0):
                    best[acc] = rule
                out.write("\t".join([r[c] for c in cols] +
                                    [rule, tax.get(acc, "not in the bacterial taxonomy table"),
                                     r["sequence"]]) + "\n")
    labels = ["none"] + [f"{b}+" for b in BINS[1:]]
    with open(prefix + "_census_scores.tsv", "w", newline="\n") as out:
        out.write("nuclease_part_score\\dna_binding_part_score\t" + "\t".join(labels) + "\n")
        for a in labels:
            out.write(a + "\t" + "\t".join(str(cells[(a, b)]) for b in labels) + "\n")
    per = Counter(best.values())
    with open(prefix + "_census_summary.tsv", "w", newline="\n") as out:
        out.write("what\tcount\n")
        out.write(f"genomes scanned\t{n_genomes}\n")
        out.write(f"genomes in the bacterial taxonomy table among those with a main-rule copy\t"
                  f"{sum(1 for a, b in best.items() if b != 'loose' and a in tax)}\n")
        out.write(f"genomes whose best copy passes the strict rule\t{per['strict']}\n")
        out.write(f"genomes whose best copy passes the main rule only\t{per['main']}\n")
        out.write(f"genomes whose best copy passes the loose rule only\t{per['loose']}\n")
        out.write(f"proteins passing the loose rule\t{n_candidates}\n")
    print(n_genomes, "genomes;", dict(per), ";", n_candidates, "candidate proteins")


if __name__ == "__main__":
    main()
