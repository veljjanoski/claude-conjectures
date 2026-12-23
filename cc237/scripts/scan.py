"""Measure sequence periodicity in every genome of a list.

For each accession in LIST.tsv whose sequence file is in DATA_DIR/genomes/,
computes the autocorrelation curves (see periodicity.py) and writes

  OUT_PREFIX.curves.npy   float64 array [genome, curve, lag 0..MAXLAG]
                          (curve order: identity, A, C, G, T, W, R, K,
                          identity on half a, identity on half b)
  OUT_PREFIX.index.tsv    one row per genome: accession, contigs used, bp used,
                          valid bp, GC content, in the order of the array

The statistics themselves are computed from these curves by scan_stats.py, so
that every variant uses the same counts.

Usage:
    python -I scan.py LIST.tsv DATA_DIR OUT_PREFIX [WORKERS] [MIN_CONTIG]
"""
import csv
import glob
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import periodicity as P  # noqa: E402

CURVES = ("identity", "A", "C", "G", "T", "W", "R", "K", "identity_half_a", "identity_half_b")


def one(job):
    acc, data_dir, min_contig = job
    files = glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.fna.gz"))
    if len(files) != 1:
        return acc, None, None
    curves, info = P.genome_autocorrelations(files[0], min_contig=min_contig)
    if info["valid_bp"] == 0:
        return acc, None, info
    return acc, np.stack([curves[c] for c in CURVES]), info


def main():
    listing, data_dir, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    min_contig = int(sys.argv[5]) if len(sys.argv) > 5 else P.MIN_CONTIG
    accs = []
    with open(listing, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["accession"] not in accs:
                accs.append(row["accession"])
    jobs = [(a, data_dir, min_contig) for a in accs]
    arrays, lines, missing = [], [], []
    with Pool(workers) as pool:
        for n, (acc, arr, info) in enumerate(pool.imap(one, jobs, chunksize=4), 1):
            if arr is None:
                missing.append(acc)
            else:
                arrays.append(arr)
                lines.append(f"{acc}\t{info['contigs_used']}\t{info['bp_used']}\t"
                             f"{info['valid_bp']}\t{info['gc']:.4f}\n")
            if n % 500 == 0:
                print(f"  {n} of {len(jobs)}", file=sys.stderr, flush=True)
    np.save(prefix + ".curves.npy", np.stack(arrays))
    with open(prefix + ".index.tsv", "w", newline="\n") as fh:
        fh.write("accession\tcontigs_used\tbp_used\tvalid_bp\tgc\n")
        fh.writelines(lines)
    print(f"measured {len(arrays)} of {len(jobs)} genomes; "
          f"{len(missing)} without a usable sequence file")
    for a in missing:
        print("  MISSING", a)


if __name__ == "__main__":
    main()
