"""Pick the genomes on which the second program is compared with the main scripts.

The check set is: every genome of every species in which the main scripts call a replacement in
any class (results/species_calls.tsv), plus every genome of 40 other species with 2 to 20
genomes, drawn with a fixed seed. It is made after the full run, so it is a check of the code,
not of the rules.

Usage:
    python -I make_check_set.py LISTING_DIR RESULTS_DIR      (writes LISTING_DIR/check_set.tsv)
"""
import csv
import random
import sys
from pathlib import Path

N_RANDOM, SEED = 40, 231


def main():
    listing, results = Path(sys.argv[1]), Path(sys.argv[2])
    with open(listing / "cyano_all.tsv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    with open(results / "species_calls.tsv", newline="", encoding="utf-8") as fh:
        called = {r["species"] for r in csv.DictReader(fh, delimiter="\t") if int(r["replacement_locus_pairs"])}
    size = {}
    for r in rows:
        size[r["species"]] = size.get(r["species"], 0) + 1
    pool = sorted(s for s, n in size.items() if 2 <= n <= 20 and s not in called)
    drawn = set(random.Random(SEED).sample(pool, N_RANDOM))
    keep = [r for r in rows if r["species"] in called or r["species"] in drawn]
    with open(listing / "check_set.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) + ["why"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in keep:
            w.writerow(dict(r, why="replacement called" if r["species"] in called else "drawn"))
    print(f"{len(called)} species with a call, {len(drawn)} drawn, {len(keep)} genomes")


if __name__ == "__main__":
    main()
