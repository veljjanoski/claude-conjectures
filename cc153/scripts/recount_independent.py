"""Independent re-count for Conjecture #153 -- shares NO code with ta_scan.py.

Purpose: ta_scan.py, run_controls.py, cg_check.py and cg_null_sim.py all rely
on one numpy counting routine (ta_scan.scan). A bug there would pass through
every result. This script recounts with plain Python strings only (no numpy,
no imports from this folder) and compares against the saved outputs.

Method (written from the definitions, not from the other script):
  * cut each sequence into consecutive 2,000-letter windows; ignore a leftover
    shorter than 2,000;
  * a letter is "unambiguous" if it is A, C, G or T (any case);
  * a pair is two neighbouring letters inside the window, both unambiguous;
  * ratio(XY) = count(XY) / ( freq(X) * freq(Y) * number_of_pairs ),
    with freq taken from the window's unambiguous letters;
  * eligible window: >= 95% unambiguous and both ratios defined;
  * scarred: ratio(TA) < 0.15.

Usage:
    python -I recount_independent.py DATA_DIR RESULTS_DIR ACCESSION [ACCESSION ...]
"""
import csv
import gzip
import sys
from pathlib import Path

WINDOW = 2000
CUTOFF = 0.15
LETTERS = "ACGT"


def sequences(path):
    name, parts = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip().upper())
    if name is not None:
        yield name, "".join(parts)


def window_stats(w):
    n = {b: w.count(b) for b in LETTERS}
    unamb = sum(n.values())
    # pairs with both letters unambiguous, counted the slow obvious way
    pairs = sum(1 for i in range(len(w) - 1) if w[i] in LETTERS and w[i + 1] in LETTERS)
    # TA and CG cannot overlap themselves, so str.count is exact for them
    ta, cg = w.count("TA"), w.count("CG")
    return n, unamb, pairs, ta, cg


def main():
    data_dir, results_dir = Path(sys.argv[1]), Path(sys.argv[2])
    saved_cg = {r["accession"]: r for r in csv.DictReader(
        open(results_dir / "cg_check.tsv", encoding="utf-8"), delimiter="\t")}
    for acc in sys.argv[3:]:
        path = next((data_dir / acc).glob("*_genomic.fna.gz"))
        per_window = {}
        tot = {"scar": [0] * 8, "rest": [0] * 8}  # A C G T pairs TA CG windows
        for name, seq in sequences(path):
            for start in range(0, len(seq) - WINDOW + 1, WINDOW):
                n, unamb, pairs, ta, cg = window_stats(seq[start:start + WINDOW])
                exp_ta = n["T"] * n["A"] / unamb ** 2 * pairs if unamb else 0
                exp_cg = n["C"] * n["G"] / unamb ** 2 * pairs if unamb else 0
                r_ta = ta / exp_ta if exp_ta > 0 else None
                per_window[(name, start)] = (n["A"], n["C"], n["G"], n["T"], ta, r_ta)
                if unamb / WINDOW < 0.95 or r_ta is None or exp_cg <= 0:
                    continue
                g = tot["scar" if r_ta < CUTOFF else "rest"]
                for i, v in enumerate((n["A"], n["C"], n["G"], n["T"], pairs, ta, cg, 1)):
                    g[i] += v

        def pooled(g, x, y, k):
            bases = sum(g[:4])
            return g[k] / (g[x] / bases * g[y] / bases * g[4])

        mine = {"scarred": tot["scar"][7], "windows": tot["scar"][7] + tot["rest"][7],
                "TA_scar": pooled(tot["scar"], 3, 0, 5), "TA_rest": pooled(tot["rest"], 3, 0, 5),
                "CG_scar": pooled(tot["scar"], 1, 2, 6), "CG_rest": pooled(tot["rest"], 1, 2, 6)}
        print(f"\n{acc}  {saved_cg[acc]['organism']}")
        print(f"  {'quantity':<10}{'independent':>14}{'original':>14}{'match':>7}")
        all_ok = True
        for k, v in mine.items():
            orig = float(saved_cg[acc][k])
            same = (v == orig) if isinstance(v, int) else abs(v - orig) < 5e-5  # file has 4 decimals
            all_ok &= same
            shown = f"{v:>14}" if isinstance(v, int) else f"{v:>14.4f}"
            print(f"  {k:<10}{shown}{orig:>14.4f}{'yes' if same else 'NO':>7}")

        # window-by-window comparison where the original per-window table exists
        table = results_dir / "windows_2000bp.tsv"
        if acc == "GCA_008632985.1" and table.exists():
            n_rows = n_bad = 0
            for r in csv.DictReader(open(table), delimiter="\t"):
                n_rows += 1
                a, c, g, t, ta, r_ta = per_window[(r["seq"], int(r["start"]))]
                counts_same = (a, c, g, t, ta) == tuple(int(r[k]) for k in ("A", "C", "G", "T", "TA_obs"))
                ratio_same = (r["ratio_local"] == "nan") if r_ta is None else abs(r_ta - float(r["ratio_local"])) < 5e-5
                n_bad += not (counts_same and ratio_same)
            print(f"  per-window table: {n_rows} windows compared, {n_bad} differ "
                  f"(independent count has {len(per_window)} windows)")
            all_ok &= n_bad == 0 and n_rows == len(per_window)
        print("  RESULT:", "all match" if all_ok else "MISMATCH")


if __name__ == "__main__":
    main()
