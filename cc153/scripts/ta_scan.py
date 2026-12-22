"""TA-dinucleotide depletion scan for Claude Conjecture #153.

Page: https://conjectures.claude.com/genome-gazing/153
Claim under test (first evidence section only):
    "Diatom genomes were scanned in 2-kb windows, which were counted as scarred
    if they had less than 15% of the TA expected from base composition. By this
    criterion, 36% of windows were scarred in the P. japonica assembly."

What this script does
    Cuts every scaffold into non-overlapping windows, and for each window
    computes   ratio = observed TA count / expected TA count.
    A window is "scarred" when ratio < cutoff.

Choices the page does NOT spell out (so each is reported as a variant):
    * "expected from base composition" -- from the WINDOW's own A/T frequency
      ("local", used as the primary reading) or the whole GENOME's ("global").
    * which windows are eligible -- the page states the >=95% unambiguous-base
      and >=90% distinct-10-mer filters for 1-kb windows only. Both filters are
      reported on and off for every window size.
    * the trailing piece of a scaffold shorter than one window is dropped.

TA is its own reverse complement, so the count does not depend on strand.

Usage:
    python -I ta_scan.py GENOME.fna.gz OUT_DIR
"""
import gzip
import sys
from pathlib import Path

import numpy as np

WINDOWS = [1000, 2000, 5000, 10000]
CUTOFFS = [0.15, 0.20, 0.25, 0.30]
PRIMARY_WINDOW = 2000
PRIMARY_CUTOFF = 0.15
MIN_UNAMBIGUOUS = 0.95   # page: "at least 95% unambiguous bases"
MIN_DISTINCT_10MER = 0.90  # page: "at least 90% distinct 10-mers"
K = 10
BASES = "ACGT"
A, C, G, T = 0, 1, 2, 3
N = 4  # anything that is not A/C/G/T

# byte -> base code, case-insensitive (assemblies are often soft-masked)
LUT = np.full(256, N, dtype=np.uint8)
for i, b in enumerate(BASES):
    LUT[ord(b)] = i
    LUT[ord(b.lower())] = i


def read_fasta(path):
    """Yield (name, uint8 code array) per sequence."""
    opener = gzip.open if str(path).endswith(".gz") else open
    name, chunks = None, []
    with opener(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    yield name, LUT[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, LUT[np.frombuffer(b"".join(chunks), dtype=np.uint8)]


def distinct_kmer_fraction(mat):
    """Per row: distinct valid K-mers / valid K-mers (NaN if none valid)."""
    n, w = mat.shape
    span = w - K + 1
    codes = np.zeros((n, span), dtype=np.int32)
    bad = np.zeros((n, span), dtype=bool)
    for j in range(K):
        col = mat[:, j:j + span]
        codes = codes * 4 + (col & 3)
        bad |= col == N
    codes[bad] = -1
    codes.sort(axis=1)
    valid = (~bad).sum(axis=1)
    # distinct values per row, then discount the -1 bucket if present
    distinct = 1 + (np.diff(codes, axis=1) != 0).sum(axis=1) - bad.any(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(valid > 0, distinct / valid, np.nan)


def scan(seqs, w):
    """Window table for window size w. Returns dict of per-window arrays."""
    cols = {k: [] for k in ("seq", "start", "base", "dinuc", "pairs", "d10")}
    for idx, (name, codes) in enumerate(seqs):
        n = len(codes) // w
        if n == 0:
            continue
        mat = codes[: n * w].reshape(n, w)
        rows = np.arange(n)[:, None]
        base = np.bincount((rows * 5 + mat).ravel(), minlength=n * 5).reshape(n, 5)
        left, right = mat[:, :-1], mat[:, 1:]
        ok = (left < N) & (right < N)  # dinucleotides fully inside the window
        di = np.where(ok, left * 4 + right, 16)
        dinuc = np.bincount((rows * 17 + di).ravel(), minlength=n * 17).reshape(n, 17)
        cols["seq"].append(np.full(n, idx))
        cols["start"].append(np.arange(n) * w)
        cols["base"].append(base[:, :4])
        cols["dinuc"].append(dinuc[:, :16])
        cols["pairs"].append(ok.sum(axis=1))
        cols["d10"].append(distinct_kmer_fraction(mat))
    return {k: np.concatenate(v) for k, v in cols.items()}


def main():
    genome, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)

    seqs = list(read_fasta(genome))
    names = [n for n, _ in seqs]
    total = sum(len(c) for _, c in seqs)
    gbase = np.zeros(4, dtype=np.int64)
    for _, c in seqs:
        gbase += np.bincount(c, minlength=5)[:4]
    gfreq = gbase / gbase.sum()
    print(f"genome: {genome.name}")
    print(f"sequences: {len(seqs)}   total length: {total:,} bp   "
          f"unambiguous: {gbase.sum():,} bp   GC: {100 * (gfreq[C] + gfreq[G]):.1f}%")

    summary = ["window_bp\tcutoff\texpectation\tfilter\teligible_windows\tscarred_windows\tpct_scarred"]
    primary = {}
    for w in WINDOWS:
        t = scan(seqs, w)
        nvalid = t["base"].sum(axis=1)
        ta_obs = t["dinuc"][:, T * 4 + A]
        with np.errstate(invalid="ignore", divide="ignore"):
            f = t["base"] / nvalid[:, None]
            exp_local = f[:, T] * f[:, A] * t["pairs"]
            exp_global = gfreq[T] * gfreq[A] * t["pairs"]
            ratio = {"local": np.where(exp_local > 0, ta_obs / exp_local, np.nan),
                     "global": np.where(exp_global > 0, ta_obs / exp_global, np.nan)}
        unamb = nvalid / w >= MIN_UNAMBIGUOUS
        nonrep = t["d10"] >= MIN_DISTINCT_10MER
        filters = {"none": np.ones(len(nvalid), dtype=bool),
                   "unambiguous>=95%": unamb,
                   "unambiguous>=95%+distinct10mer>=90%": unamb & nonrep}
        for exp_name, r in ratio.items():
            for filt_name, keep in filters.items():
                keep = keep & ~np.isnan(r)
                for cut in CUTOFFS:
                    scarred = int((r[keep] < cut).sum())
                    pct = 100 * scarred / keep.sum()
                    summary.append(f"{w}\t{cut:.2f}\t{exp_name}\t{filt_name}\t{int(keep.sum())}\t{scarred}\t{pct:.2f}")
        if w == PRIMARY_WINDOW:
            primary = dict(t=t, ratio=ratio, nvalid=nvalid, ta_obs=ta_obs, unamb=unamb, nonrep=nonrep)

    (out_dir / "summary.tsv").write_text("\n".join(summary) + "\n")

    # per-window table for the primary setting, so every count can be audited
    t, ratio = primary["t"], primary["ratio"]
    with open(out_dir / f"windows_{PRIMARY_WINDOW}bp.tsv", "w") as fh:
        fh.write("seq\tstart\tunambiguous\tA\tC\tG\tT\tTA_obs\tratio_local\tratio_global\tdistinct10mer\n")
        for i in range(len(t["start"])):
            b = t["base"][i]
            fh.write(f"{names[t['seq'][i]]}\t{t['start'][i]}\t{primary['nvalid'][i]}\t{b[A]}\t{b[C]}\t{b[G]}\t{b[T]}\t"
                     f"{primary['ta_obs'][i]}\t{ratio['local'][i]:.4f}\t{ratio['global'][i]:.4f}\t{t['d10'][i]:.4f}\n")

    # headline + internal control: all 16 dinucleotides, scarred vs unscarred
    r = ratio["local"]
    keep = primary["unamb"] & ~np.isnan(r)
    scar = keep & (r < PRIMARY_CUTOFF)
    rest = keep & ~(r < PRIMARY_CUTOFF)
    print(f"\nPRIMARY: {PRIMARY_WINDOW}-bp windows, cutoff {PRIMARY_CUTOFF}, local expectation, "
          f">=95% unambiguous")
    print(f"  eligible windows: {int(keep.sum()):,}   scarred: {int(scar.sum()):,}   "
          f"= {100 * scar.sum() / keep.sum():.1f}%   (page reports 36%)")

    lines = ["dinucleotide\tobs_over_exp_scarred\tobs_over_exp_unscarred"]
    for name, mask in (("scarred", scar), ("unscarred", rest)):
        b = t["base"][mask].sum(axis=0)
        fr = b / b.sum()
        d = t["dinuc"][mask].sum(axis=0)
        primary[name] = d / (np.outer(fr, fr).ravel() * t["pairs"][mask].sum())
    for i in range(16):
        lines.append(f"{BASES[i // 4]}{BASES[i % 4]}\t{primary['scarred'][i]:.3f}\t{primary['unscarred'][i]:.3f}")
    (out_dir / "dinucleotides.tsv").write_text("\n".join(lines) + "\n")
    print("\n" + "\n".join(lines))
    print(f"\nwrote: {out_dir / 'summary.tsv'}, {out_dir / f'windows_{PRIMARY_WINDOW}bp.tsv'}, "
          f"{out_dir / 'dinucleotides.tsv'}")


if __name__ == "__main__":
    main()
