"""Does CG depletion travel with the TA "scar"? (follow-up to Conjecture #153)

Observation from ta_scan.py on P. japonica: TA-scarred windows are also short
of CG (obs/exp 0.38 vs 0.89 elsewhere). Lost CG (CG->TG/CA, the usual fate of
methylated CpG) produces the same TG/CA products the page attributes to TA
loss, so the two signals overlap.

Questions this script answers, per genome, in 2-kb windows:
  1. In the scarred genomes, is CG lower inside the scar than outside it?
  2. Null: in UNscarred diatoms, are the most TA-poor windows also CG-poor?
     (If yes, the association is a general property of TA-poor DNA, not the scar.)

Windows: non-overlapping 2 kb, >=95% unambiguous. Ratios are observed/expected
from the window's own base composition, pooled over each group of windows.

Usage:
    python -I cg_check.py REPORT.json DATA_DIR OUT_DIR
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import ta_scan as s  # noqa: E402

W = 2000
CUTOFF = 0.15
WORKERS = 5
A, C, G, T = s.A, s.C, s.G, s.T
TA, CG, TG, CA, AT, GC = T * 4 + A, C * 4 + G, T * 4 + G, C * 4 + A, A * 4 + T, G * 4 + C
BINS = [0, 0.15, 0.30, 0.45, 0.60, 10.0]


def pooled(t, mask):
    """Pooled obs/exp for all 16 dinucleotides over the masked windows, + GC%."""
    if mask.sum() == 0:
        return np.full(16, np.nan), np.nan
    b = t["base"][mask].sum(axis=0)
    fr = b / b.sum()
    d = t["dinuc"][mask].sum(axis=0)
    return d / (np.outer(fr, fr).ravel() * t["pairs"][mask].sum()), 100 * (fr[C] + fr[G])


def ranks(x):
    """Average ranks (ties share a rank)."""
    _, inv, cnt = np.unique(x, return_inverse=True, return_counts=True)
    end = np.cumsum(cnt)
    return ((end - cnt + 1 + end) / 2)[inv]


def one(path):
    acc = path.parent.name
    try:
        t = s.scan(list(s.read_fasta(path)), W)
        nvalid = t["base"].sum(axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            f = t["base"] / nvalid[:, None]
            r_ta = t["dinuc"][:, TA] / (f[:, T] * f[:, A] * t["pairs"])
            r_cg = t["dinuc"][:, CG] / (f[:, C] * f[:, G] * t["pairs"])
        ok = (nvalid / W >= s.MIN_UNAMBIGUOUS) & np.isfinite(r_ta) & np.isfinite(r_cg)
        scar = ok & (r_ta < CUTOFF)
        rest = ok & ~(r_ta < CUTOFF)
        out = {"accession": acc, "windows": int(ok.sum()), "scarred": int(scar.sum())}
        for name, mask in (("scar", scar), ("rest", rest)):
            d, gc = pooled(t, mask)
            for lab, i in (("TA", TA), ("CG", CG), ("TG", TG), ("CA", CA), ("AT", AT), ("GC", GC)):
                out[f"{lab}_{name}"] = d[i]
            out[f"gcpct_{name}"] = gc
        # null for unscarred genomes: the 5% most TA-poor windows vs the rest
        if ok.sum() >= 200:
            thr = np.quantile(r_ta[ok], 0.05)
            low = ok & (r_ta <= thr)
            d_low, gc_low = pooled(t, low)
            d_hi, gc_hi = pooled(t, ok & ~low)
            out.update(TA_low5=d_low[TA], CG_low5=d_low[CG], CG_other95=d_hi[CG],
                       gcpct_low5=gc_low, gcpct_other95=gc_hi,
                       spearman_TA_CG=float(np.corrcoef(ranks(r_ta[ok]), ranks(r_cg[ok]))[0, 1]))
        bins = []
        for lo, hi in zip(BINS[:-1], BINS[1:]):
            m = ok & (r_ta >= lo) & (r_ta < hi)
            d, gc = pooled(t, m)
            bins.append((lo, hi, int(m.sum()), d[CG], d[TG], d[CA], gc))
        out["bins"] = bins
        out["error"] = ""
        return out
    except Exception as e:
        return {"accession": acc, "error": f"{type(e).__name__}: {e}"}


def fmt(v):
    return f"{v:.4f}" if isinstance(v, float) else str(v)


def main():
    report, data_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    meta = {r["accession"]: r["organism"]["organism_name"] for r in json.load(open(report))["reports"]}
    paths = sorted(data_dir.glob("GCA_*/*_genomic.fna.gz"), key=lambda p: -p.stat().st_size)
    with Pool(WORKERS) as pool:
        rows = pool.map(one, paths, chunksize=1)
    rows.sort(key=lambda r: -r.get("scarred", 0) / max(r.get("windows", 1), 1))
    cols = ["accession", "organism", "windows", "scarred",
            "TA_scar", "TA_rest", "CG_scar", "CG_rest", "TG_scar", "TG_rest", "CA_scar", "CA_rest",
            "AT_scar", "AT_rest", "GC_scar", "GC_rest", "gcpct_scar", "gcpct_rest",
            "TA_low5", "CG_low5", "CG_other95", "gcpct_low5", "gcpct_other95", "spearman_TA_CG", "error"]
    with open(out_dir / "cg_check.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            r["organism"] = meta.get(r["accession"], "")
            fh.write("\t".join(fmt(r.get(c, "")) for c in cols) + "\n")
    with open(out_dir / "cg_bins.tsv", "w", encoding="utf-8") as fh:
        fh.write("accession\torganism\tTA_ratio_from\tTA_ratio_to\twindows\tCG\tTG\tCA\tgc_pct\n")
        for r in rows:
            for b in r.get("bins", []):
                fh.write(f"{r['accession']}\t{r['organism']}\t" + "\t".join(fmt(x) for x in b) + "\n")
    print(f"wrote cg_check.tsv and cg_bins.tsv: {len(rows)} genomes, "
          f"{sum(1 for r in rows if r.get('error'))} errors")


if __name__ == "__main__":
    main()
