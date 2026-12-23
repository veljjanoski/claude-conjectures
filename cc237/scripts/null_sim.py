"""No-signal simulation for the periodicity scan.

For N genomes drawn at random (fixed seed) from LIST.tsv, makes a random
sequence with the same contig lengths and the same base composition but no
periodicity of any kind, and measures it exactly as scan.py + scan_stats.py
measure a real genome (main variant). Shows what the statistics do when
there is nothing to find.

This null has no genes, no codon rhythm and no one-turn wave. The real
genomes outside Bacteroidales (outside_set.tsv) are the like-for-like control
for those; this simulation only calibrates the z score and the readings.

Writes RESULTS_DIR/null_sim.tsv (one row per simulated genome) and
RESULTS_DIR/null_sim_summary.tsv.

Usage:
    python -I null_sim.py LIST.tsv DATA_DIR RESULTS_DIR N [WORKERS]
"""
import csv
import glob
import random
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import periodicity as P  # noqa: E402
import synth  # noqa: E402
from scan_stats import READINGS, STAT_COLS, VARIANTS, combined_ratio, measure_variant  # noqa: E402

SEED = 237


def one(job):
    k, acc, data_dir = job
    files = glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.fna.gz"))
    if len(files) != 1:
        return acc, None
    contigs = [c for _, c in P.read_fasta(files[0]) if len(c) >= P.MIN_CONTIG]
    if not contigs:
        return acc, None
    rng = np.random.default_rng([SEED, k])
    fake = [("s", c) for c in synth.iid_like(contigs, rng)]
    curves, _ = P.contig_curves(fake)
    return acc, measure_variant(curves.__getitem__, "main")


def main():
    listing, data_dir, results, n = sys.argv[1], sys.argv[2], Path(sys.argv[3]), int(sys.argv[4])
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    with open(listing, newline="") as fh:
        accs = sorted({row["accession"] for row in csv.DictReader(fh, delimiter="\t")})
    random.Random(SEED).shuffle(accs)
    jobs = [(k, a, data_dir) for k, a in enumerate(accs[:n])]
    band = VARIANTS["main"][2]
    rows = []
    with Pool(workers) as pool:
        for acc, m in pool.imap(one, jobs, chunksize=2):
            if m is not None:
                rows.append((acc, m))
    with open(results / "null_sim.tsv", "w", newline="\n") as fh:
        fh.write("template_accession\t" + "\t".join(STAT_COLS) + "\tratio_combined\t"
                 + "\t".join(READINGS) + "\n")
        for acc, m in rows:
            fh.write(acc + "\t" + "\t".join(f"{m[c]:.4g}" for c in STAT_COLS)
                     + f"\t{combined_ratio(m):.4g}\t"
                     + "\t".join(str(int(bool(rule(m, band)))) for rule in READINGS.values()) + "\n")
    z2 = np.array([m["z2_long"] for _, m in rows])
    z1 = np.array([m["z1_long"] for _, m in rows])
    with open(results / "null_sim_summary.tsv", "w", newline="\n") as fh:
        fh.write("quantity\tvalue\n")
        fh.write(f"simulated_genomes\t{len(rows)}\n")
        for name, z in (("z2_long", z2), ("z1_long", z1)):
            fh.write(f"{name}_mean\t{z.mean():.3f}\n{name}_sd\t{z.std(ddof=1):.3f}\n"
                     f"{name}_max\t{z.max():.3f}\n")
        fh.write(f"z2_long_above_4\t{int((z2 > 4).sum())}\n")
        fh.write(f"z2_long_above_8\t{int((z2 > 8).sum())}\n")
        for rname, rule in READINGS.items():
            fh.write(f"pass_{rname}\t{sum(bool(rule(m, band)) for _, m in rows)}\n")
    print(open(results / "null_sim_summary.tsv").read())


if __name__ == "__main__":
    main()
