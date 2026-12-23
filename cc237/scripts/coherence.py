"""How far does the periodic pattern stay in step along the DNA?

The page: "The pattern's phase drifted only slowly along the DNA, with
coherence halving every 1.0-1.2 kb in one Prevotella genome." It does not say
which genome or how coherence was measured. Here, for every genome in
LIST.tsv: the identity autocorrelation is computed out to MAXLAG bp, the size
of the two-turn and one-turn waves is read in sliding lag windows (WIDTH bp
wide, every STEP bp), the noise floor (root mean square of the background
amplitudes, median over the genome's windows) is removed in quadrature, and a straight line is
fitted to ln(size) against distance over the leading run of windows in which
the wave is above the noise floor. Half-distance = ln 2 / slope.

Writes RESULTS_DIR/coherence.tsv (one row per genome) and
RESULTS_DIR/coherence_curve.tsv (every window of every genome).

Usage:
    python -I coherence.py LIST.tsv DATA_DIR RESULTS_DIR
"""
import csv
import glob
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import periodicity as P  # noqa: E402

MAXLAG = 6000
WIDTH = 200
STEP = 100
FIRST = 60
MIN_WINDOWS = 5


def window_sizes(ac, period, guard_period):
    rows = []
    lo = FIRST
    while lo + WIDTH + P.DETREND // 2 < len(ac):
        win = (lo, lo + WIDTH)
        lags, x = P.prepare(ac, win)
        amp = P.amplitude_at(lags, x, [period])[0][0]
        bg = P.amplitude_at(lags, x, P.background_periods(win, guard_period))[0]
        floor = float(np.sqrt((bg ** 2).mean()))
        rows.append((lo + WIDTH / 2, float(amp), floor))
        lo += STEP
    return rows


def half_distance(rows):
    """ln 2 / decay rate over the leading windows that are above the noise floor."""
    d, y = [], []
    # a 200-bp window has only about ten background frequencies, so its own
    # floor is noisy: use the median floor over all windows of the genome
    floor = float(np.median([r[2] for r in rows]))
    for centre, amp, _ in rows:
        if amp <= 2 ** 0.5 * floor:      # corrected size would be below the floor
            break
        d.append(centre)
        y.append(0.5 * np.log(amp ** 2 - floor ** 2))
    if len(d) < MIN_WINDOWS:
        return float("nan"), len(d)
    slope = np.polyfit(d, y, 1)[0]
    return (float(np.log(2) / -slope) if slope < 0 else float("inf")), len(d)


def main():
    listing, data_dir, results = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    with open(listing, newline="") as fh:
        todo = list(csv.DictReader(fh, delimiter="\t"))
    with open(results / "coherence.tsv", "w", newline="\n") as out, \
            open(results / "coherence_curve.tsv", "w", newline="\n") as curve:
        out.write("accession\trole\tspecies\ttwo_turn_period\thalf_distance_two_turn_bp\twindows_two_turn\t"
                  "half_distance_one_turn_bp\twindows_one_turn\n")
        curve.write("accession\twave\twindow_centre_bp\tsize\tnoise_floor\n")
        for row in todo:
            acc = row["accession"]
            f = glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.fna.gz"))[0]
            contigs = P.read_fasta(f)
            same, valid, tot = P.pair_counts(contigs, maxlag=MAXLAG)
            ac = P.autocorrelation(same, valid, tot)
            p2 = P.measure(ac)["p2"]
            res = []
            for wave, period in (("two_turn", p2), ("one_turn", p2 / 2)):
                rows = window_sizes(ac, period, p2)
                res += list(half_distance(rows))
                for centre, amp, floor in rows:
                    curve.write(f"{acc}\t{wave}\t{centre:.0f}\t{amp:.4g}\t{floor:.4g}\n")
            out.write(f"{acc}\t{row['role']}\t{row['gtdb_species']}\t{p2:.2f}\t{res[0]:.0f}\t{res[1]}\t"
                      f"{res[2]:.0f}\t{res[3]}\n")
    print(open(results / "coherence.tsv").read())


if __name__ == "__main__":
    main()
