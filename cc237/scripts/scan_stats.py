"""Statistics of the periodicity scan, for every reading and variant.

Reads the autocorrelation curves written by scan.py and the genome lists, and
writes into RESULTS_DIR:

  genome_stats.tsv     one row per genome, main variant: taxonomy, size, and
                       every statistic of periodicity.measure()
  scan_summary.tsv     for each variant, reading and group of genomes: how many
                       genomes, how many pass
  threshold_curve.tsv  main variant: genomes passing as the z cutoff moves
  genus_counts.tsv     main variant, reading "two_turn_z8": passes per genus
  period_hist.tsv      main variant: best two-turn period of passing genomes

The page's criteria are "a z score above 8 at long distances and above 4 for
odd harmonics" and "autocorrelation at 300-1,100 bp ... 0.25 of that at
60-250 bp". The page does not define these statistics, so the READINGS below
are this re-run's own; the page's count of 358 cannot be recomputed exactly.

Usage:
    python -I scan_stats.py RESULTS_DIR LISTING_DIR PREFIX [PREFIX ...]
(PREFIX as given to scan.py, e.g. data/scan data/outside data/named)
The number of worker processes is the constant WORKERS.
"""
import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import periodicity as P  # noqa: E402
from scan import CURVES  # noqa: E402

EDGE = 0.011   # a best period this close to the end of the search band is not a peak
WORKERS = 8

# name -> (curve, detrend length, two-turn band)
VARIANTS = {
    "main": ("identity", 43, (20.5, 22.5)),
    "class_W": ("W", 43, (20.5, 22.5)),
    "class_R": ("R", 43, (20.5, 22.5)),
    "class_K": ("K", 43, (20.5, 22.5)),
    "letter_A": ("A", 43, (20.5, 22.5)),
    "letter_C": ("C", 43, (20.5, 22.5)),
    "letter_G": ("G", 43, (20.5, 22.5)),
    "letter_T": ("T", 43, (20.5, 22.5)),
    "detrend_87": ("identity", 87, (20.5, 22.5)),
    "detrend_21": ("identity", 21, (20.5, 22.5)),
    "band_21_22": ("identity", 43, (21.0, 22.0)),
    "no_codon_smoothing": ("identity", 43, (20.5, 22.5)),
}


def is_peak(m, band):
    return band[0] + EDGE < m["p2"] < band[1] - EDGE


def combined_ratio(m):
    s = (m["a1_short"] ** 2 + m["a2_short"] ** 2) ** 0.5
    return (m["a1_long"] ** 2 + m["a2_long"] ** 2) ** 0.5 / s if s > 0 else float("nan")


# Each reading: does this genome "have the 21-22-bp periodicity"?
READINGS = {
    # the two-turn wave itself clears z 8 at long distances and keeps a quarter of its size
    "two_turn_z8": lambda m, band: is_peak(m, band) and m["z2_long"] > 8 and m["ratio2"] > 0.25,
    # the page's numbers, placed on this re-run's statistics: the stronger of the one-turn
    # and two-turn waves clears z 8 at long distances, the two-turn wave (the first odd
    # harmonic) clears z 4, and the whole wave keeps a quarter of its size
    "page_cutoffs": lambda m, band: (is_peak(m, band) and max(m["z1_long"], m["z2_long"]) > 8
                                     and m["z2_long"] > 4 and combined_ratio(m) > 0.25),
    # as page_cutoffs, and the third harmonic also clears z 4
    "page_cutoffs_and_third": lambda m, band: (is_peak(m, band)
                                               and max(m["z1_long"], m["z2_long"]) > 8
                                               and m["z2_long"] > 4 and m["z3_long"] > 4
                                               and combined_ratio(m) > 0.25),
    # the two-turn wave clears z 4 only
    "two_turn_z4": lambda m, band: is_peak(m, band) and m["z2_long"] > 4,
    # two_turn_z8, and the wave also shows (z above HALF_Z) in each of two disjoint
    # halves of the genome, so it is not the work of one repeat array
    "two_turn_z8_both_halves": lambda m, band: (READINGS["two_turn_z8"](m, band)
                                                and min(m["z2_half_a"], m["z2_half_b"]) > HALF_Z),
    # two_turn_z8 without periods next to 21.0 bp: the page left out genomes with
    # "a 10.50-bp period", and 21 bp is also exactly seven codons
    "two_turn_z8_not_21.0": lambda m, band: (READINGS["two_turn_z8"](m, band)
                                             and abs(m["p2"] - 21.0) > NEAR_21),
}
HALF_Z = 4.0
NEAR_21 = 0.05

STAT_COLS = ("p2", "z2_long", "z1_long", "z3_long", "z2_short", "z1_short", "a2_long",
             "a2_short", "a1_long", "a1_short", "ratio2", "ratio1", "p1_free", "z1_free",
             "z2_half_a", "z2_half_b")


def measure_variant(curve_of, vname):
    """Statistics of one genome under one variant. curve_of(name) returns a curve."""
    curve, detrend, band = VARIANTS[vname]
    smooth = vname != "no_codon_smoothing"
    m = P.measure(np.asarray(curve_of(curve)), detrend=detrend, two_band=band, codon_smooth=smooth)
    for half in ("a", "b"):
        ac = np.asarray(curve_of("identity_half_" + half))
        if curve == "identity" and np.isfinite(ac[1:]).all():
            m["z2_half_" + half] = P.z_at(ac, P.LONG_WINDOW, m["p2"], m["p2"], detrend, smooth)[1]
        else:
            m["z2_half_" + half] = float("nan")   # halves are kept for the identity curve only
    return m


_OPEN = {}


def _measure_job(job):
    """One genome under one variant, in a worker process."""
    prefix, i, vname = job
    if prefix not in _OPEN:
        _OPEN[prefix] = np.load(prefix + ".curves.npy", mmap_mode="r")
    curves = _OPEN[prefix]
    return measure_variant(lambda name: curves[i, CURVES.index(name)], vname)


def load(listing_dir, prefixes):
    tax = {}
    for name in ("scan_set.tsv", "outside_set.tsv"):
        with open(Path(listing_dir) / name, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                tax.setdefault(row["accession"], row)
    named = {}
    with open(Path(listing_dir) / "page_named_genomes.tsv", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            named[row["accession"]] = row
    genomes, seen = [], set()
    for prefix in prefixes:
        with open(prefix + ".index.tsv", newline="") as fh:
            for i, row in enumerate(csv.DictReader(fh, delimiter="\t")):
                acc = row["accession"]
                if acc in seen:
                    continue
                seen.add(acc)
                t = tax.get(acc)
                n = named.get(acc)
                g = {"accession": acc, "prefix": prefix, "i": i,
                     "contigs_used": row["contigs_used"], "bp_used": row["bp_used"],
                     "gc": row["gc"],
                     "group": t["group"] if t else "named_only",
                     "phylum": t["phylum"] if t else "", "order": t["order"] if t else "",
                     "family": t["family"] if t else (n["gtdb_family"] if n else ""),
                     "genus": t["genus"] if t else (n["gtdb_species"].split()[0] if n else ""),
                     "species": t["species"] if t else (n["gtdb_species"] if n else ""),
                     "page_role": n["role"] if n else ""}
                genomes.append(g)
    return genomes


def groups_of(g):
    out = []
    if g["group"] in ("Bacteroidales", "RFP12"):
        out += ["scan_set", "scan_" + g["group"]]
        if g["genus"] == "Prevotella":
            out.append("scan_Prevotella")
    elif g["group"] != "named_only":
        out.append(g["group"])
    if g["page_role"] == "page_periodic_reference":
        out.append("page_periodic_17")
    if g["page_role"] == "page_nonperiodic_control":
        out.append("page_nonperiodic_4")
    return out


def main():
    results, listing_dir, prefixes = Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
    genomes = load(listing_dir, prefixes)
    summary = []
    pool = Pool(WORKERS)
    for vname, (curve, detrend, band) in VARIANTS.items():
        stats = pool.map(_measure_job, [(g["prefix"], g["i"], vname) for g in genomes], chunksize=50)
        counts = {}
        for g, m in zip(genomes, stats):
            for grp in groups_of(g):
                for rname, rule in READINGS.items():
                    if rname == "two_turn_z8_both_halves" and curve != "identity":
                        continue
                    n, k = counts.get((rname, grp), (0, 0))
                    counts[(rname, grp)] = (n + 1, k + bool(rule(m, band)))
        for (rname, grp), (n, k) in sorted(counts.items()):
            summary.append((vname, rname, grp, n, k))
        if vname != "main":
            continue
        with open(results / "genome_stats.tsv", "w", newline="\n") as fh:
            fh.write("accession\tgroup\tpage_role\tphylum\torder\tfamily\tgenus\tspecies\t"
                     "contigs_used\tbp_used\tgc\t" + "\t".join(STAT_COLS)
                     + "\tratio_combined\t" + "\t".join(READINGS) + "\n")
            for g, m in zip(genomes, stats):
                fh.write("\t".join([g["accession"], g["group"], g["page_role"], g["phylum"],
                                    g["order"], g["family"], g["genus"], g["species"],
                                    g["contigs_used"], g["bp_used"], g["gc"]]
                                   + [f"{m[c]:.4g}" if c not in ("p2", "p1_free") else f"{m[c]:.2f}"
                                      for c in STAT_COLS]
                                   + [f"{combined_ratio(m):.4g}"]
                                   + [str(int(bool(rule(m, band)))) for rule in READINGS.values()])
                         + "\n")
        scan = [(g, m) for g, m in zip(genomes, stats) if g["group"] in ("Bacteroidales", "RFP12")]
        with open(results / "threshold_curve.tsv", "w", newline="\n") as fh:
            fh.write("z2_long_cutoff\tscan_set\tscan_Bacteroidales\tscan_RFP12\tscan_Prevotella\t"
                     "outside_random\tother_Bacteroidota_random\tpage_periodic_17\tpage_nonperiodic_4\n")
            for cut in (3, 4, 5, 6, 8, 10, 12, 15, 20, 30, 50):
                def n_pass(sel):
                    return sum(1 for g, m in zip(genomes, stats)
                               if sel(g) and is_peak(m, band) and m["z2_long"] > cut)
                fh.write("\t".join(str(x) for x in (
                    cut,
                    n_pass(lambda g: g["group"] in ("Bacteroidales", "RFP12")),
                    n_pass(lambda g: g["group"] == "Bacteroidales"),
                    n_pass(lambda g: g["group"] == "RFP12"),
                    n_pass(lambda g: g["group"] == "Bacteroidales" and g["genus"] == "Prevotella"),
                    n_pass(lambda g: g["group"] == "outside_random"),
                    n_pass(lambda g: g["group"] == "other_Bacteroidota_random"),
                    n_pass(lambda g: g["page_role"] == "page_periodic_reference"),
                    n_pass(lambda g: g["page_role"] == "page_nonperiodic_control"))) + "\n")
        rule = READINGS["two_turn_z8"]
        genus = {}
        for g, m in scan:
            key = (g["group"], g["family"], g["genus"])
            n, k = genus.get(key, (0, 0))
            genus[key] = (n + 1, k + bool(rule(m, band)))
        with open(results / "genus_counts.tsv", "w", newline="\n") as fh:
            fh.write("order\tfamily\tgenus\tgenomes\tpass_two_turn_z8\n")
            for key, (n, k) in sorted(genus.items(), key=lambda kv: (-kv[1][1], kv[0])):
                fh.write("\t".join(key) + f"\t{n}\t{k}\n")
        hist = {}
        for g, m in scan:
            if rule(m, band):
                b = f"{np.floor(m['p2'] * 10 + 1e-6) / 10:.1f}"
                hist[b] = hist.get(b, 0) + 1
        with open(results / "period_hist.tsv", "w", newline="\n") as fh:
            fh.write("two_turn_period_from\tgenomes_pass_two_turn_z8\n")
            for b in sorted(hist):
                fh.write(f"{b}\t{hist[b]}\n")
    pool.close()
    with open(results / "scan_summary.tsv", "w", newline="\n") as fh:
        fh.write("variant\treading\tgroup\tgenomes\tpass\tpercent\n")
        for v, r, grp, n, k in summary:
            fh.write(f"{v}\t{r}\t{grp}\t{n}\t{k}\t{100 * k / n:.2f}\n")
    print(f"{len(genomes)} genomes; wrote genome_stats.tsv, scan_summary.tsv, "
          "threshold_curve.tsv, genus_counts.tsv, period_hist.tsv")


if __name__ == "__main__":
    main()
