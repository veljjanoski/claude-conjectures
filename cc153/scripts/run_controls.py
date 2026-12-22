"""Run the #153 TA-depletion scan on every downloaded diatom assembly.

Page claim under test: scarred 2-kb windows (observed/expected TA < 0.15) are
"36% of windows in P. japonica and at most 0.4% in 98 other diatom assemblies".
The page does not list its 98 assemblies, so this uses every public diatom
GenBank assembly (see fetch_diatoms.py) -- a superset chosen without looking
at the results.

Usage:
    python -I run_controls.py REPORT.json DATA_DIR OUT.tsv
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import ta_scan as s  # noqa: E402

CUTOFF = 0.15
WORKERS = 5
A, C, G, T = s.A, s.C, s.G, s.T


def pct(mask, keep):
    return 100 * (mask & keep).sum() / keep.sum() if keep.sum() else float("nan")


def one(path):
    acc = path.parent.name
    try:
        seqs = list(s.read_fasta(path))
        total = sum(len(c) for _, c in seqs)
        gbase = np.zeros(4, dtype=np.int64)
        for _, c in seqs:
            gbase += np.bincount(c, minlength=5)[:4]
        gf = gbase / gbase.sum()
        out = {"accession": acc, "total_bp": total, "gc_pct": 100 * (gf[C] + gf[G])}
        for w in (2000, 1000):
            t = s.scan(seqs, w)
            nvalid = t["base"].sum(axis=1)
            ta = t["dinuc"][:, T * 4 + A]
            with np.errstate(invalid="ignore", divide="ignore"):
                f = t["base"] / nvalid[:, None]
                r_local = ta / (f[:, T] * f[:, A] * t["pairs"])
                r_global = ta / (gf[T] * gf[A] * t["pairs"])
            ok = (nvalid / w >= s.MIN_UNAMBIGUOUS) & np.isfinite(r_local)
            nonrep = t["d10"] >= s.MIN_DISTINCT_10MER
            first100 = np.arange(len(ok)) < 100_000_000 // w  # page: "first 100 Mb of each"
            k = f"{w // 1000}kb"
            out[f"windows_{k}"] = int(ok.sum())
            out[f"scarred_{k}"] = int(((r_local < CUTOFF) & ok).sum())
            out[f"pct_{k}"] = pct(r_local < CUTOFF, ok)
            out[f"pct_{k}_global"] = pct(r_global < CUTOFF, ok)
            out[f"pct_{k}_nonrepeat"] = pct(r_local < CUTOFF, ok & nonrep)
            out[f"pct_{k}_first100Mb"] = pct(r_local < CUTOFF, ok & first100)
            if w == 2000:  # genome-wide dinucleotide ratios, for context
                d = t["dinuc"].sum(axis=0)
                b = t["base"].sum(axis=0)
                fr = b / b.sum()
                exp = np.outer(fr, fr).ravel() * t["pairs"].sum()
                out["TA_genome"] = d[T * 4 + A] / exp[T * 4 + A]
                out["CG_genome"] = d[C * 4 + G] / exp[C * 4 + G]
                out["median_ratio_2kb"] = float(np.median(r_local[ok])) if ok.sum() else float("nan")
        out["error"] = ""
        return out
    except Exception as e:
        return {"accession": acc, "error": f"{type(e).__name__}: {e}"}


def main():
    report, data_dir, out_path = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    meta = {r["accession"]: r for r in json.load(open(report))["reports"]}
    paths = sorted(p for p in data_dir.glob("GCA_*/*_genomic.fna.gz"))
    # biggest first so the pool does not end on one huge genome
    paths.sort(key=lambda p: -p.stat().st_size)
    with Pool(WORKERS) as pool:
        rows = pool.map(one, paths, chunksize=1)
    cols = ["accession", "organism", "level", "total_bp", "gc_pct",
            "windows_2kb", "scarred_2kb", "pct_2kb", "pct_2kb_global", "pct_2kb_nonrepeat",
            "pct_2kb_first100Mb", "windows_1kb", "scarred_1kb", "pct_1kb", "pct_1kb_global",
            "pct_1kb_nonrepeat", "pct_1kb_first100Mb", "TA_genome", "CG_genome",
            "median_ratio_2kb", "error"]
    rows.sort(key=lambda r: -r.get("pct_2kb", -1) if r.get("pct_2kb") == r.get("pct_2kb") else 1)
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            m = meta.get(r["accession"], {})
            r["organism"] = m.get("organism", {}).get("organism_name", "")
            r["level"] = m.get("assembly_info", {}).get("assembly_level", "")
            fh.write("\t".join(f"{r[c]:.4f}" if isinstance(r.get(c), float) else str(r.get(c, ""))
                               for c in cols) + "\n")
    print(f"wrote {out_path}: {len(rows)} assemblies, "
          f"{sum(1 for r in rows if r.get('error'))} errors")


if __name__ == "__main__":
    main()
