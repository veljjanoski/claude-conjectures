"""Pool the outgroup tests over the species and apply the page's criteria (section 3).

Reads RESULTS_DIR/outgroup_tests.tsv (fit_outgroup.py) and, when present,
RESULTS_DIR/outgroup_sim.tsv (outgroup_sim.py). Pools each test over the
species by random effects (DerSimonian-Laird, as pool_slopes.py), each
species weighted by its own bootstrap standard error.

Writes
  RESULTS_DIR/outgroup_pooled.tsv     one row per source x variant x component x test
      source            "real" or the scenario of the known-answer control
      species           species pooled
      pooled, lo, hi    pooled value and 95% interval (for ln_mk also as a ratio)
      positive          species with a value above zero
      clearly_positive  species whose own 95% interval lies above zero
      clearly_negative  ... below zero
  RESULTS_DIR/outgroup_criteria.tsv   the page's thresholds applied to the main variant

The page's thresholds ("specified in advance"): for the pooled slope "a lower
confidence limit above 0.2"; for individual species "a frequency difference
above 0.05 or a McDonald-Kreitman ratio above 1.5".

Usage:
    python -I pool_outgroup.py RESULTS_DIR
"""
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import popfit as F  # noqa: E402

TESTS = ("freq_diff", "freq_diff_all", "freq_diff_raw", "slope", "slope_no_error", "slope_error_doubled",
         "slope_error_disagreement", "slope_error_10pct", "slope_error_25pct", "ln_mk")
SLOPE_LIMIT, FREQ_LIMIT, MK_LIMIT = 0.2, 0.05, 1.5


def read(path, source=None):
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            r["source"] = source or r["scenario"]
            yield r


def main():
    results = Path(sys.argv[1])
    rows = list(read(results / "outgroup_tests.tsv", "real"))
    if (results / "outgroup_sim.tsv").exists():
        rows += list(read(results / "outgroup_sim.tsv"))
    groups = {}
    for r in rows:
        if r["test"] in TESTS and r["se"] and float(r["se"]) > 0 and math.isfinite(float(r["value"])):
            groups.setdefault((r["source"], r["variant"], r["component"], r["test"]), []).append(r)
    with open(results / "outgroup_pooled.tsv", "w", newline="\n") as fh:
        fh.write("source\tvariant\tcomponent\ttest\tspecies\tpooled\tlo\thi\tratio\tratio_lo\tratio_hi\t"
                 "positive\tclearly_positive\tclearly_negative\n")
        for key in sorted(groups):
            g = groups[key]
            est, se, _ = F.random_effects([float(r["value"]) for r in g], [float(r["se"]) for r in g])
            lo, hi = est - 1.96 * se, est + 1.96 * se
            ratio = [f"{math.exp(v):.4f}" for v in (est, lo, hi)] if key[3] == "ln_mk" else ["", "", ""]
            fh.write("\t".join(key) + f"\t{len(g)}\t{est:.6f}\t{lo:.6f}\t{hi:.6f}\t" + "\t".join(ratio)
                     + f"\t{sum(float(r['value']) > 0 for r in g)}\t{sum(float(r['lo']) > 0 for r in g)}"
                     f"\t{sum(float(r['hi']) < 0 for r in g)}\n")
    with open(results / "outgroup_criteria.tsv", "w", newline="\n") as fh:
        fh.write("component\tcriterion\tresult\n")
        for comp in ("whole", "control_whole"):
            g = groups.get(("real", "main", comp, "slope"), [])
            est, se, _ = F.random_effects([float(r["value"]) for r in g], [float(r["se"]) for r in g])
            fh.write(f"{comp}\tpooled slope, lower confidence limit above {SLOPE_LIMIT}\t"
                     f"{'yes' if est - 1.96 * se > SLOPE_LIMIT else 'no'} ({est:.4f}, {est - 1.96 * se:.4f} to "
                     f"{est + 1.96 * se:.4f}, {len(g)} species)\n")
            fd = {r["species"]: float(r["value"]) for r in groups.get(("real", "main", comp, "freq_diff"), [])}
            mk = {r["species"]: math.exp(float(r["value"])) for r in groups.get(("real", "main", comp, "ln_mk"), [])}
            fh.write(f"{comp}\tspecies with a frequency difference above zero\t{sum(v > 0 for v in fd.values())} of {len(fd)}\n")
            fh.write(f"{comp}\tspecies with a frequency difference above {FREQ_LIMIT}\t"
                     f"{sum(v > FREQ_LIMIT for v in fd.values())} of {len(fd)}\n")
            fh.write(f"{comp}\tspecies with a McDonald-Kreitman ratio above {MK_LIMIT}\t"
                     f"{sum(v > MK_LIMIT for v in mk.values())} of {len(mk)}\n")
            fh.write(f"{comp}\tspecies meeting either\t"
                     f"{sum(fd.get(s, 0) > FREQ_LIMIT or mk.get(s, 0) > MK_LIMIT for s in set(fd) | set(mk))} of "
                     f"{len(set(fd) | set(mk))}\n")


if __name__ == "__main__":
    main()
