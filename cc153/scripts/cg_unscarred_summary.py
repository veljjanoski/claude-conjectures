"""Summarise the unscarred-genome controls from results/cg_check.tsv.

Two controls, because the first one alone is misleading:

  A. "low 5%": in each unscarred genome, CG in the 5% most TA-poor windows
     relative to the other 95%. Weak control: those windows have a TA ratio
     around 0.45, nowhere near the scar's 0.15 cutoff.

  B. Like-for-like: in each unscarred genome, CG in the few windows that DO
     fall under the scar cutoff (TA ratio < 0.15) relative to the rest. Only
     genomes with at least MIN_WINDOWS such windows are used.

Usage:
    python -I cg_unscarred_summary.py RESULTS_DIR
"""
import csv
import statistics as st
import sys
from pathlib import Path

SCARRED = {"GCA_008632985.1", "GCA_977969985.1", "GCA_988277055.1"}
MIN_WINDOWS = 20


def num(r, k):
    return float(r[k]) if r.get(k) not in ("", "nan", None) else float("nan")


def main():
    rows = list(csv.DictReader(open(Path(sys.argv[1]) / "cg_check.tsv", encoding="utf-8"), delimiter="\t"))
    print("Scarred genomes: CG in scar / CG outside")
    for r in rows:
        if r["accession"] in SCARRED:
            print(f"  {r['organism']:<32}{num(r, 'CG_scar') / num(r, 'CG_rest'):.2f}   "
                  f"({r['scarred']} of {r['windows']} windows under the cutoff)")
    uns = [r for r in rows if r["accession"] not in SCARRED]

    low5 = sorted(num(r, "CG_low5") / num(r, "CG_other95") for r in uns if r.get("CG_low5") not in ("", None))
    ta5 = sorted(num(r, "TA_low5") for r in uns if r.get("TA_low5") not in ("", None))
    rho = sorted(num(r, "spearman_TA_CG") for r in uns if r.get("spearman_TA_CG") not in ("", None))
    print(f"\nControl A, low 5% ({len(low5)} unscarred genomes with at least 200 eligible windows)")
    print(f"  CG ratio: median {st.median(low5):.2f}, min {low5[0]:.2f}, max {low5[-1]:.2f}; "
          f"below 0.9 in {sum(x < 0.9 for x in low5)}, below 0.8 in {sum(x < 0.8 for x in low5)}")
    print(f"  TA ratio of those windows: median {st.median(ta5):.2f}, range {ta5[0]:.2f}-{ta5[-1]:.2f}")
    print(f"  Spearman rho(TA ratio, CG ratio): median {st.median(rho):.2f}, max {rho[-1]:.2f}")

    sel = sorted((r for r in uns if int(r["scarred"]) >= MIN_WINDOWS),
                 key=lambda r: num(r, "CG_scar") / num(r, "CG_rest"))
    ratio = [num(r, "CG_scar") / num(r, "CG_rest") for r in sel]
    print(f"\nControl B, like-for-like ({len(sel)} unscarred genomes with at least {MIN_WINDOWS} windows under the cutoff)")
    print(f"  CG ratio: median {st.median(ratio):.2f}, min {ratio[0]:.2f}, max {ratio[-1]:.2f}; "
          f"below 0.8 in {sum(x < 0.8 for x in ratio)}, below 0.5 in {sum(x < 0.5 for x in ratio)}, "
          f"above 1.0 in {sum(x > 1 for x in ratio)}")
    print(f"  {'accession':<17}{'organism':<36}{'windows':>9}{'under':>7}{'CG under':>10}{'CG rest':>9}{'ratio':>7}")
    for r, x in zip(sel, ratio):
        print(f"  {r['accession']:<17}{r['organism'][:34]:<36}{r['windows']:>9}{r['scarred']:>7}"
              f"{num(r, 'CG_scar'):>10.2f}{num(r, 'CG_rest'):>9.2f}{x:>7.2f}")


if __name__ == "__main__":
    main()
