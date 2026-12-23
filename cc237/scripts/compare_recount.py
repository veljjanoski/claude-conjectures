"""Compare the independent re-count (recount_independent.py) with the main code.

Part A: per-genome scan statistics. Recomputes them with the main code for
the genomes in RECOUNT_DIR/scan.tsv and reports the largest difference in
each column.

Part B: for each species in RECOUNT_DIR, compares
  - the table of lined-up letters, cell by cell, with ALN_DIR/<species>.npz
  - SNP rows: position, alleles, counts, row outcome y and raw scores x, xc
  - the summary numbers: SNPs, calibration rows, pct_better, calib, slope,
    control slope (main code: variant "main", model "plain")

Part C (when RESULTS_DIR is given): the re-count's adjusted and
frequency-weighted slopes (RECOUNT_DIR/<species>.extra.tsv) against
RESULTS_DIR/species_slopes.tsv, and its pooled slopes (RECOUNT_DIR/pool.tsv)
against RESULTS_DIR/pooled_slopes.tsv.

Part D (when RESULTS_DIR is given): the re-count's outgroup tests
(RECOUNT_DIR/<species>.outgroup.tsv) against RESULTS_DIR/outgroup_tests.tsv
and outgroup_info.tsv, main variant. The two programs evaluate the selection
formula differently (one exactly, one from a table), so the slopes agree to
about three decimals, not to the last digit.

Usage:
    python -I compare_recount.py DATA_DIR ALN_DIR RECOUNT_DIR SPECIES_SETS.tsv [RESULTS_DIR]
"""
import csv
import glob
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fit_species as S  # noqa: E402
import periodicity as P  # noqa: E402
import popfit as F  # noqa: E402
from align_species import slug  # noqa: E402


def part_a(data_dir, recount_dir):
    with open(recount_dir / "scan.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    cols = ("a2_long", "z2_long", "z1_long", "a2_short", "ratio2")
    worst = {c: 0.0 for c in cols}
    p2_diff = 0
    for r in rows:
        f = glob.glob(str(data_dir / "genomes" / r["accession"] / "*_genomic.fna.gz"))[0]
        same, valid, tot = P.pair_counts(P.read_fasta(f))
        m = P.measure(P.autocorrelation(same, valid, tot))
        p2_diff += abs(m["p2"] - float(r["p2"])) > 0.005
        for c in cols:
            a, b = m[c], float(r[c])
            worst[c] = max(worst[c], abs(a - b) / max(abs(a), abs(b), 1e-12))
    print(f"Part A: {len(rows)} genomes")
    print(f"  genomes with a different best two-turn period: {p2_diff}")
    for c in cols:
        print(f"  largest relative difference in {c}: {worst[c]:.2e}")


def part_b(aln_dir, recount_dir, listing):
    roles = {}
    with open(listing, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            roles[row["species"]] = row["role"]
    for f in sorted(recount_dir.glob("*.summary.tsv")):
        name = f.name[: -len(".summary.tsv")]
        species = next(s for s in roles if slug(s) == name)
        z = np.load(aln_dir / (name + ".npz"))
        calls, starts = z["calls"], z["starts"]
        other = np.load(recount_dir / (name + ".calls.npy"))
        accs = (recount_dir / (name + ".accessions.txt")).read_text().split()
        print(f"Part B: {species}")
        print(f"  genomes: {len(calls)} and {len(other)}; same order: {accs == list(z['accessions'])}")
        if calls.shape == other.shape:
            print(f"  lined-up letters: {calls.size} cells, {int((calls != other).sum())} differ; "
                  f"{int((calls < 4).sum())} called in both counts")
        else:
            print(f"  lined-up tables differ in shape: {calls.shape} and {other.shape}")
        # main code, main variant, with the row-level values kept
        ref = calls[0]
        bounds = list(starts) + [len(ref)]
        contigs = [("c", ref[s: e - 1]) for s, e in zip(bounds[:-1], bounds[1:])]
        same, valid, tot = P.pair_counts(contigs)
        p2 = P.measure(P.autocorrelation(same, valid, tot))["p2"]
        genes, covered = F.predict_genes(ref, starts)
        cache = {"p2": p2, "tabs": F.codon_tables(ref, genes, covered), "covered": covered}
        rows, info = S.run_variant(species, roles[species], calls, starts, "main", {}, cache,
                                   keep_rows=True)
        mine = {(r[3], r[7]): r for r in rows
                if r[4] == "all" and r[5] == "plain" and r[6] == "major_allele"}
        theirs = {}
        with open(f, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                theirs[r["site_class"]] = r
        for cls in ("silent", "intergenic"):
            t, w, c = theirs[cls], mine[(cls, "whole")], mine[(cls, "control_whole")]
            print(f"  {cls}: SNPs {w[8]} / {t['snps']}; calibration rows {info['calib_rows_' + cls]} / "
                  f"{t['calibration_rows']}; pct_better {w[9]} / {t['pct_better']}; "
                  f"calib {w[11]} / {t['calib']}; slope {w[15]} / {t['slope']}; "
                  f"control slope {c[15]} / {t['control_slope']}   (main / re-count)")
        letters = "ACGT"
        srows = {}
        with open(recount_dir / (name + ".snps.tsv"), newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                srows[(r["site_class"], int(r["position"]))] = r
        n_same, n_mine, worst = 0, 0, 0.0
        for cls in ("silent", "intergenic"):
            k = info["rows_" + cls]
            for pos, maj, mnr, y, x, xc in zip(k["pos"], k["major"], k["minor"], k["y"], k["x"], k["xc"]):
                n_mine += 1
                r = srows.get((cls, int(pos)))
                if r is None or r["major"] != letters[maj] or r["minor"] != letters[mnr] \
                        or int(float(r["y"])) != int(y):
                    continue
                n_same += 1
                for a, b in ((x, float(r["x"])), (xc, float(r["xc"]))):
                    worst = max(worst, abs(a - b))
        print(f"  SNP rows: {n_mine} in the main code, {len(srows)} in the re-count, "
              f"{n_same} identical in position, alleles and outcome; "
              f"largest difference in a raw score: {worst:.2e}")


def part_c(recount_dir, results):
    with open(results / "species_slopes.tsv", newline="") as fh:
        main_rows = {(r["species"], r["variant"], r["site_class"], r["snp_subset"], r["model"], r["scale"],
                      r["component"]): r for r in csv.DictReader(fh, delimiter="\t")}
    pairs = (("slope_adj", "adjusted", "major_allele", "whole", "slope"),
             ("control_adj", "adjusted", "major_allele", "control_whole", "slope"),
             ("slope_w_plain", "plain", "frequency_weighted", "whole", "slope"),
             ("slope_w_adj", "adjusted", "frequency_weighted", "whole", "slope"),
             ("control_w_adj", "adjusted", "frequency_weighted", "control_whole", "slope"),
             ("calib_adj", "adjusted", "major_allele", "whole", "calib"),
             ("ceiling", "adjusted", "major_allele", "whole", "ceiling"),
             ("snps", "adjusted", "major_allele", "whole", "snps"))
    for f in sorted(recount_dir.glob("*.extra.tsv")):
        with open(f, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                print(f"Part C: {r['species']}, {r['site_class']}   (main / re-count)")
                for col, model, scale, comp, field in pairs:
                    m = main_rows[(r["species"], "main", r["site_class"], "all", model, scale, comp)][field]
                    diff = abs(float(m) - float(r[col]))
                    print(f"  {col}: {m} / {r[col]}   difference {diff:.1e}")
    if (recount_dir / "pool.tsv").exists():
        with open(results / "pooled_slopes.tsv", newline="") as fh:
            pooled = {(r["scale"], r["component"]): r for r in csv.DictReader(fh, delimiter="\t")
                      if (r["variant"], r["site_class"], r["snp_subset"], r["model"], r["group"])
                      == ("main", "silent", "all", "adjusted", "periodic_17")}
        print("Part C: pooled slopes, 17 periodic species, silent, adjusted   (main / re-count)")
        with open(recount_dir / "pool.tsv", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                m = pooled[(r["scale"], r["component"])]
                worst = max(abs(float(m[k]) - float(r[k])) for k in ("pooled", "lo", "hi"))
                print(f"  {r['scale']}, {r['component']}: {m['pooled']} ({m['lo']} to {m['hi']}), "
                      f"{m['species']} species / {r['pooled']} ({r['lo']} to {r['hi']}), "
                      f"{r['species']} species   largest difference {worst:.1e}")


def part_d(recount_dir, results):
    with open(results / "outgroup_tests.tsv", newline="") as fh:
        tests = {(r["species"], r["component"], r["test"]): r for r in csv.DictReader(fh, delimiter="\t")
                 if r["variant"] == "main"}
    with open(results / "outgroup_info.tsv", newline="") as fh:
        info = {r["species"]: r for r in csv.DictReader(fh, delimiter="\t") if r["variant"] == "main"}
    counts = {"n_improving": ("freq_diff", "n1"), "n_worsening": ("freq_diff", "n2"),
              "fixed_improving": ("ln_mk", "n1"), "fixed_worsening": ("ln_mk", "n2"),
              "snp_improving": ("ln_mk", "n3"), "snp_worsening": ("ln_mk", "n4")}
    for f in sorted(recount_dir.glob("*.outgroup.tsv")):
        with open(f, newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        species = rows[0]["species"]
        print(f"Part D: {species}   (main / re-count)")
        worst_count, worst = 0, {}
        for r in rows:
            q, comp = r["quantity"], {"control": "control_whole"}.get(r["component"], r["component"])
            if comp == "all":
                if q == "error_share":
                    m = tests[(species, "whole", "error_share")]["value"]
                elif q in info[species]:
                    m = info[species][q]
                else:
                    continue
            elif q in counts:
                m = tests[(species, comp, counts[q][0])][counts[q][1]]
            else:
                m = tests[(species, comp, q)]["value"]
            diff = abs(float(m) - float(r["value"]))
            if q in counts or q in ("snps_in_class", "snps_polarised", "fixed_differences", "sites_compared",
                                    "branch_first", "branch_second", "genomes"):
                worst_count = max(worst_count, diff)
            else:
                kind = "slopes" if q.startswith("slope") else "other values"
                worst[kind] = max(worst.get(kind, 0), diff)
            if q in ("snps_polarised", "fixed_differences", "freq_diff", "ln_mk", "slope", "slope_no_error"):
                print(f"  {r['component']}, {q}: {m} / {r['value']}")
        print(f"  largest difference: counts {worst_count:.0f}; "
              + "; ".join(f"{k} {v:.1e}" for k, v in sorted(worst.items())))


def main():
    data_dir, aln_dir, recount_dir, listing = (Path(sys.argv[1]), Path(sys.argv[2]),
                                               Path(sys.argv[3]), sys.argv[4])
    part_a(data_dir, recount_dir)
    part_b(aln_dir, recount_dir, listing)
    if len(sys.argv) > 5:
        part_c(recount_dir, Path(sys.argv[5]))
        part_d(recount_dir, Path(sys.argv[5]))


if __name__ == "__main__":
    main()
