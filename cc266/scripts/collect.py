"""Turn the per-pair spacer tables into count arrays, one per filter reading.

Reads MATCHED_DIR/<pair_id>.tsv.gz (from run_pairs.py) for the pairs listed in
PAIRS.tsv and writes
  OUT_DIR/pair_counts.npz      counts[reading, pair, type, d] for d = 0..100 bp,
                               plus the reading names, type names and pair ids
  OUT_DIR/counts.tsv           the same, summed over pairs
  OUT_DIR/collect_summary.tsv  per reading and type: changed spacers of 1-100 bp,
                               their median length, share that are multiples of
                               3 bp, share whose two flanking proteins are both
                               identical between the genomes

Filter readings (the page states filters only for its later data sets:
"spacers of 30-700 bp on contigs of at least 20 kb", "excluded array-like loci"):

  page_filters  both spacer copies 30-700 bp, both contigs >= 20 kb, no repeat
                row in the spacer, flanking-protein containment >= 0.2
  no_length     as page_filters without the length and contig limits
  with_repeats  as page_filters, keeping spacers that overlap a repeat row
  bound_ok      page_filters + both spacer boundaries agree between the genomes
                (control for shifted gene-start annotation; the same test is
                applied to gene ends, so it also thins convergent spacers)
  six_genes     page_filters + two more intact genes on each side are also
                matched in the same order (control for wrongly paired spacers)
  cont_50       page_filters with containment >= 0.5 (stricter protein match)
  cont_any      page_filters with no containment threshold
  len_30_99, len_100_199, len_200_700
                page_filters split by the length of the SHORTER copy, so that
                divergent and convergent spacers of similar length are compared
  bound_not_ok  page_filters minus bound_ok: at least one spacer boundary does
                not agree between the genomes

Usage:
    python -I collect.py PAIRS.tsv MATCHED_DIR OUT_DIR
"""
import csv
import gzip
import sys
from pathlib import Path

import numpy as np

TYPES = ("divergent", "tandem", "convergent")
MAX_D = 100
LEN_CAP = 5000


def _len_ok(r):
    return 30 <= r["len_a"] <= 700 and 30 <= r["len_b"] <= 700 and r["contig_min"] >= 20000


def _page(r):
    return _len_ok(r) and not r["rep"] and r["cont"] >= 0.2


READINGS = {
    "page_filters": _page,
    "no_length":    lambda r: not r["rep"] and r["cont"] >= 0.2,
    "with_repeats": lambda r: _len_ok(r) and r["cont"] >= 0.2,
    "bound_ok":     lambda r: _page(r) and r["bound_ok"],
    "six_genes":    lambda r: _page(r) and r["ctx"] >= 2,
    "cont_50":      lambda r: _len_ok(r) and not r["rep"] and r["cont"] >= 0.5,
    "cont_any":     lambda r: _len_ok(r) and not r["rep"],
    "len_30_99":    lambda r: _page(r) and min(r["len_a"], r["len_b"]) < 100,
    "len_100_199":  lambda r: _page(r) and 100 <= min(r["len_a"], r["len_b"]) < 200,
    "len_200_700":  lambda r: _page(r) and min(r["len_a"], r["len_b"]) >= 200,
    "bound_not_ok": lambda r: _page(r) and not r["bound_ok"],
}


def parse_row(row):
    return {"type": row["type"], "len_a": int(row["len_a"]), "len_b": int(row["len_b"]),
            "contig_min": int(row["contig_min"]), "cont": float(row["cont"]),
            "bound_ok": row["bound_ok"] == "1", "ctx": int(row["ctx"]),
            "rep": row["rep"] == "1", "ident": int(row["ident"])}


def read_rows(path):
    with gzip.open(path, "rt") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            yield parse_row(row)


def main():
    pairs, matched, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(pairs, newline="") as fh:
        ids = [row["pair_id"] for row in csv.DictReader(fh, delimiter="\t")]
    ids = [p for p in ids if (matched / (p + ".tsv.gz")).exists()]
    names = list(READINGS)
    counts = np.zeros((len(names), len(ids), len(TYPES), MAX_D + 1), dtype=np.int32)
    # histogram of shorter-copy lengths (last bin = LEN_CAP or longer), for the medians
    lengths = np.zeros((len(names), len(TYPES), LEN_CAP + 1), dtype=np.int64)
    ident2 = np.zeros((len(names), len(TYPES)), dtype=np.int64)
    for pi, pair_id in enumerate(ids):
        for r in read_rows(matched / (pair_id + ".tsv.gz")):
            d = abs(r["len_a"] - r["len_b"])
            if d > MAX_D:
                continue
            ti = TYPES.index(r["type"])
            for ri, name in enumerate(names):
                if READINGS[name](r):
                    counts[ri, pi, ti, d] += 1
                    ident2[ri, ti] += r["ident"] == 2
                    lengths[ri, ti, min(r["len_a"], r["len_b"], LEN_CAP)] += 1
        if (pi + 1) % 1000 == 0:
            print(f"  {pi + 1} of {len(ids)}", file=sys.stderr, flush=True)
    np.savez_compressed(out_dir / "pair_counts.npz", counts=counts, readings=np.array(names),
                        types=np.array(TYPES), pair_ids=np.array(ids))
    pooled = counts.sum(axis=1)
    with open(out_dir / "counts.tsv", "w", newline="\n") as fh:
        fh.write("reading\tsize_bp\t" + "\t".join(TYPES) + "\n")
        for ri, name in enumerate(names):
            for d in range(1, MAX_D + 1):
                fh.write(f"{name}\t{d}\t" + "\t".join(str(pooled[ri, ti, d]) for ti in range(3)) + "\n")
    with open(out_dir / "collect_summary.tsv", "w", newline="\n") as fh:
        fh.write("reading\ttype\tchanges_1_100bp\tchanges_4_70bp\tmedian_shorter_copy_bp\t"
                 "share_multiple_of_3_in_4_70bp\tshare_both_flanking_proteins_identical\n")
        for ri, name in enumerate(names):
            for ti, t in enumerate(TYPES):
                n = int(pooled[ri, ti, 1:].sum())
                n470 = int(pooled[ri, ti, 4:71].sum())
                m3 = int(pooled[ri, ti, 6:70:3].sum())
                # lower median: first length at which half of the spacers are reached
                med = int(np.searchsorted(np.cumsum(lengths[ri, ti]), n / 2)) if n else ""
                fh.write(f"{name}\t{t}\t{n}\t{n470}\t{med}\t"
                         f"{m3 / n470 if n470 else 0:.4f}\t{ident2[ri, ti] / n if n else 0:.4f}\n")
    print(f"{len(ids)} pairs; changes of 4-70 bp under page_filters: "
          + ", ".join(f"{t} {pooled[0, ti, 4:71].sum()}" for ti, t in enumerate(TYPES)))


if __name__ == "__main__":
    main()
