"""Pool the per-species slopes (page section 2) and apply the page's criterion.

Reads RESULTS_DIR/species_slopes.tsv (from fit_species.py) and writes

  RESULTS_DIR/pooled_slopes.tsv   for every variant, site class, SNP subset,
                                  model, scale and component, and for each
                                  group of species (below)
  RESULTS_DIR/criterion.tsv       the page's criterion applied to each variant
  RESULTS_DIR/species_gate.tsv    per species: is there a usable pattern?

Gate. A slope is b / c, where c says how well the fitted pattern predicts the
letter at unvaried sites. If the genome has no such pattern, c is noise and
the slope means nothing. A species therefore counts only where c is clearly
above zero when the pattern is fitted on one half of the genome and c is
measured on the other half (variant split_half, calib_z >= GATE_Z). The
wrong-period variants are split variants themselves and are gated on their own
calib_z.

Columns of pooled_slopes.tsv
  species, gated_out  species pooled, and species left out by the gate
  pooled, se          random-effects (DerSimonian-Laird) pooled slope
  lo, hi              pooled +/- 1.96 se
  tau2                between-species variance
  median_pct_better   median over species of the share of SNPs at which the
                      better-fitting allele is the major one
  median_ceiling      median over species of the top value of the major_allele
                      slope (see fit_species.py)
  positive, negative  species whose own 95% interval lies above / below zero

Groups
  periodic_17            the page's 17 "periodic" species
  periodic_se_below_0.3  those whose "whole" slope has a standard error below
                         0.3 here (the page's rule for keeping a species);
                         the same species are used for every component
  nonperiodic_4          the page's four "nonperiodic" species

The page's criterion, "a slope of at least 0.45 after adjustment for
neighboring bases and gene composition", is applied to the pooled slope of
the periodic species at silent sites, adjusted model, whole pattern, on both
scales.

Usage:
    python -I pool_slopes.py RESULTS_DIR
"""
import csv
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import popfit as F  # noqa: E402

SE_LIMIT = 0.3
CRITERION = 0.45
GATE_Z = 5.0
PARENT = {"control_whole": "whole", "control_two_turn": "two_turn", "control_one_turn": "one_turn"}


def main():
    results = Path(sys.argv[1])
    with open(results / "species_slopes.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    # gate values: calib_z of the split variants
    gate = {}
    for r in rows:
        if r["snp_subset"] == "all" and r["scale"] == "major_allele" and r["calib_z"] \
                and r["component"] not in PARENT:
            gate[(r["species"], r["variant"], r["site_class"], r["model"], r["component"])] = float(r["calib_z"])

    def gate_z(r):
        variant = r["variant"] if r["variant"].startswith("wrong_period") else "split_half"
        cls = "silent" if r["site_class"] == "fourfold" else r["site_class"]
        comp = PARENT.get(r["component"], r["component"])
        model = "plain" if r["variant"] == "calib_by_pair" else r["model"]
        return gate.get((r["species"], variant, cls, model, comp), float("nan"))

    groups = {}
    for r in rows:
        key = (r["variant"], r["site_class"], r["snp_subset"], r["model"], r["scale"], r["component"])
        groups.setdefault(key, []).append(r)
    whole_se = {(r["species"],) + (r["variant"], r["site_class"], r["snp_subset"], r["model"], r["scale"]):
                float(r["se"]) for r in rows if r["component"] == "whole"}
    lines = []
    for key, rs in groups.items():
        passed = [r for r in rs if gate_z(r) >= GATE_Z and float(r["se"]) > 0]
        sets = {
            "periodic_17": ("periodic", lambda r: True),
            "periodic_se_below_0.3": ("periodic",
                                      lambda r: whole_se.get((r["species"],) + key[:5], 9) < SE_LIMIT),
            "nonperiodic_4": ("nonperiodic", lambda r: True),
        }
        for gname, (role, extra) in sets.items():
            everyone = [r for r in rs if r["role"] == role]
            use = [r for r in passed if r["role"] == role and extra(r)]
            gated = sum(1 for r in everyone if not gate_z(r) >= GATE_Z)
            if not use:
                lines.append(list(key) + [gname, 0, gated] + [""] * 10)
                continue
            est = [float(r["slope"]) for r in use]
            se = [float(r["se"]) for r in use]
            pooled, pse, tau2 = F.random_effects(est, se)
            lines.append(list(key) + [
                gname, len(use), gated, f"{pooled:.4f}", f"{pse:.4f}", f"{pooled - 1.96 * pse:.4f}",
                f"{pooled + 1.96 * pse:.4f}", f"{tau2:.4f}",
                f"{statistics.median(float(r['pct_better']) for r in use):.2f}",
                f"{statistics.median(float(r['ceiling']) for r in use):.4f}",
                sum(float(r["lo"]) > 0 for r in use), sum(float(r["hi"]) < 0 for r in use),
                sum(int(r["snps"]) for r in use)])
    with open(results / "pooled_slopes.tsv", "w", newline="\n") as fh:
        fh.write("variant\tsite_class\tsnp_subset\tmodel\tscale\tcomponent\tgroup\tspecies\tgated_out\t"
                 "pooled\tse\tlo\thi\ttau2\tmedian_pct_better\tmedian_ceiling\tpositive\tnegative\tsnps\n")
        for ln in lines:
            fh.write("\t".join(str(v) for v in ln) + "\n")
    with open(results / "criterion.tsv", "w", newline="\n") as fh:
        fh.write("variant\tscale\tgroup\tspecies\tpooled_slope\tlo\thi\tthreshold\tmet\n")
        for ln in lines:
            if ln[1:4] == ["silent", "all", "adjusted"] and ln[5] == "whole" \
                    and ln[6].startswith("periodic") and ln[7]:
                fh.write(f"{ln[0]}\t{ln[4]}\t{ln[6]}\t{ln[7]}\t{ln[9]}\t{ln[11]}\t{ln[12]}\t{CRITERION}\t"
                         f"{'yes' if float(ln[9]) >= CRITERION else 'no'}\n")
    with open(results / "species_gate.tsv", "w", newline="\n") as fh:
        fh.write("species\trole\tvariant\tsite_class\tmodel\tcomponent\tsplit_calib_z\tusable\n")
        seen = set()
        for r in rows:
            if not (r["variant"] == "split_half" or r["variant"].startswith("wrong_period")):
                continue
            k = (r["species"], r["variant"], r["site_class"], r["model"], r["component"])
            if k in gate and k not in seen:
                seen.add(k)
                fh.write("\t".join([r["species"], r["role"], r["variant"], r["site_class"], r["model"],
                                    r["component"], f"{gate[k]:.1f}",
                                    "yes" if gate[k] >= GATE_Z else "no"]) + "\n")
    print(open(results / "criterion.tsv").read())


if __name__ == "__main__":
    main()
