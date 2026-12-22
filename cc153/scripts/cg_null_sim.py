"""Control for cg_check.py: could TA loss ALONE explain the low CG in the scar?

Worry: mutating TA -> TG or CA adds G and C bases but can never create a CG
pair (the new G always follows T; the new C always precedes A). So it raises
the *expected* CG count without raising the observed one, and CG obs/exp must
fall a little by arithmetic alone.

Test: take each scarred genome's UNscarred windows, mutate TA -> TG/CA (half
each) at the rate needed to bring TA down to the scar's level, and re-measure
CG obs/exp. If the simulated CG stays well above the real scar's CG, the CG
shortfall is a separate signal and not a by-product of TA loss.

Usage:
    python -I cg_null_sim.py DATA_DIR ACCESSION [ACCESSION ...]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import ta_scan as s  # noqa: E402
from cg_check import CA, CG, CUTOFF, TA, TG, W, pooled  # noqa: E402

A, C, G, T = s.A, s.C, s.G, s.T


def masks(t):
    nvalid = t["base"].sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        f = t["base"] / nvalid[:, None]
        r_ta = t["dinuc"][:, TA] / (f[:, T] * f[:, A] * t["pairs"])
        r_cg = t["dinuc"][:, CG] / (f[:, C] * f[:, G] * t["pairs"])
    ok = (nvalid / W >= s.MIN_UNAMBIGUOUS) & np.isfinite(r_ta) & np.isfinite(r_cg)
    return ok & (r_ta < CUTOFF), ok & ~(r_ta < CUTOFF)


def main():
    data_dir = Path(sys.argv[1])
    rng = np.random.default_rng(153)
    print("accession\tTA_scar\tCG_scar_real\tCG_rest_real\tmutation_rate\tTA_rest_simulated\t"
          "CG_rest_simulated\tTG_scar_real\tTG_rest_simulated")
    for acc in sys.argv[2:]:
        path = next((data_dir / acc).glob("*_genomic.fna.gz"))
        seqs = [(n, c.copy()) for n, c in s.read_fasta(path)]
        t = s.scan(seqs, W)
        scar, rest = masks(t)
        d_scar, _ = pooled(t, scar)
        d_rest, _ = pooled(t, rest)
        rate = 1 - d_scar[TA] / d_rest[TA]  # fraction of TA to remove
        for _, c in seqs:
            n = (len(c) // W) * W
            if n == 0:  # scaffold shorter than one window: not scanned
                continue
            # TA sites wholly inside one window (same pairs the scan counts)
            i = np.flatnonzero((c[:n - 1] == T) & (c[1:n] == A))
            i = i[(i % W) != W - 1]
            i = i[rng.random(len(i)) < rate]
            to_tg = rng.random(len(i)) < 0.5
            c[i[to_tg] + 1] = G   # TA -> TG
            c[i[~to_tg]] = C      # TA -> CA
        t2 = s.scan(seqs, W)
        d_sim, _ = pooled(t2, rest)  # same windows as the real "rest"
        print(f"{acc}\t{d_scar[TA]:.3f}\t{d_scar[CG]:.3f}\t{d_rest[CG]:.3f}\t{rate:.3f}\t"
              f"{d_sim[TA]:.3f}\t{d_sim[CG]:.3f}\t{d_scar[TG]:.3f}\t{d_sim[TG]:.3f}")


if __name__ == "__main__":
    main()
