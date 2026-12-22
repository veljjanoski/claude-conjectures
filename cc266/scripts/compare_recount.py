"""Compare the independent re-count with the main pipeline, cell by cell.

A cell is one (sister pair, spacer type, length change in bp) count under the
page_filters reading, for length changes of 1-100 bp. Every pair in SAMPLE.tsv
that the main pipeline produced a table for is compared; a pair missing from
the re-count output counts as all zeros there.

Usage:
    python -I compare_recount.py results/pair_counts.npz SAMPLE.tsv results/recount_independent.tsv
"""
import csv
import sys

import numpy as np


def main():
    npz, sample, recount = sys.argv[1:4]
    z = np.load(npz)
    readings = [str(x) for x in z["readings"]]
    types = [str(x) for x in z["types"]]
    index = {str(p): i for i, p in enumerate(z["pair_ids"])}
    main_counts = z["counts"][readings.index("page_filters")]
    with open(sample, newline="") as fh:
        wanted = [row["pair_id"] for row in csv.DictReader(fh, delimiter="\t")]
    pairs = [p for p in wanted if p in index]
    other = {p: np.zeros(main_counts.shape[1:], dtype=np.int64) for p in pairs}
    stray = 0
    with open(recount, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["pair_id"] in other:
                other[row["pair_id"]][types.index(row["type"]), int(row["d"])] += int(row["n"])
            else:
                stray += int(row["n"])
    cells = differing = total_main = total_other = 0
    bad_pairs = []
    for p in pairs:
        a = main_counts[index[p]][:, 1:].astype(np.int64)
        b = other[p][:, 1:]
        cells += int(((a > 0) | (b > 0)).sum())
        diff = int((a != b).sum())
        differing += diff
        total_main += int(a.sum())
        total_other += int(b.sum())
        if diff:
            bad_pairs.append(p)
    print(f"pairs in sample: {len(wanted)}; with a main-pipeline table: {len(pairs)}")
    print(f"changes of 1-100 bp: main pipeline {total_main}, independent re-count {total_other}")
    print(f"non-empty cells compared: {cells}; cells that differ: {differing}")
    print(f"pairs with any difference: {len(bad_pairs)} {' '.join(bad_pairs[:20])}")
    print(f"re-count changes in pairs without a main-pipeline table: {stray}")
    for ti, t in enumerate(types):
        a = sum(int(main_counts[index[p]][ti, 4:71].sum()) for p in pairs)
        b = sum(int(other[p][ti, 4:71].sum()) for p in pairs)
        print(f"{t} changes of 4-70 bp: main {a}, re-count {b}")


if __name__ == "__main__":
    main()
