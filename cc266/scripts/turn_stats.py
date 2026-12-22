"""Whole-turn statistics with bootstrap intervals, for every reading and subset.

Reads pair_counts.npz (from collect.py) and the pair list, and writes
  OUT_DIR/fits.tsv          one line per (reading, subset, statistic, fit, interval unit)
  OUT_DIR/period_scan.tsv   every period 9.0-14.0 bp: value and log-likelihood
                            (page_filters, all pairs)
  OUT_DIR/genus_excess.tsv  the excess in every well-sampled genus
  OUT_DIR/relative_frequency.tsv  every change size 4-70 bp: count per spacer
                            type and count / smooth background, for two
                            backgrounds (all pairs; page_filters and bound_ok)

Statistics (see turnfit.py for the models):
  n_<type>            changes of 4-70 bp
  pref_<type>         whole-turn preference, Poisson fit on 4-70 bp, period 11.2
  rel_one_turn        divergent changes of 11-12 bp, observed / smooth background
  rel_1.5_turn        divergent changes of 17 bp, observed / smooth background
  excess              divergent minus convergent, logistic fit on 7-60 bp
  excess_beyond       the same on 15-60 bp ("beyond the one-turn peak")
  excess_tandem       tandem minus convergent, 7-60 bp
  step3_<type>        3-bp steps: the count at each multiple of 3 bp from 9 to 69
                      divided by the mean count of its two neighbouring sizes,
                      averaged (1 = multiples of 3 do not stand out)
  period_div          best period of the divergent preference (9.0-14.0, step 0.1)
  period_excess       best period of the excess
  genera_*            how many genera have >= 150 divergent and >= 150 convergent
                      changes of 7-60 bp, and the share of them with excess > 0

Fit variants: `base` is quadratic background, cosine peaking at whole turns, as
the page words its regression. Others change one thing:
  deg3 / deg4 / deg5  background degree
  free_phase          adds a sine term; the value is still the cosine coefficient
  mult3               adds an indicator for sizes that are multiples of 3 bp
  drop3               leaves multiples of 3 bp out of the fit altogether
  from14 / from17     other starts for excess_beyond (the page gives no range)
  no_cosine_bg        background for rel_* from a fit without the cosine
  genus_capped        no genus contributes more than 1,000 divergent + convergent
                      changes of 7-60 bp (larger genera are scaled down)
  wave_amplitude / wave_peak_bp   free-phase description: full amplitude and the
                      position of the first peak; no interval (see turnfit.wave)
  null_sim            NOT an estimate: mean and central 95% range of the statistic
                      in data simulated with no wave at all (Poisson counts drawn
                      from a degree-5 smooth fit to each spacer type). It shows
                      how far background shape alone moves each statistic.

Intervals: 2.5th-97.5th percentile of bootstrap draws that resample sister
pairs (`pair`) or whole genera (`genus`; wider when genera differ, and the
safer one to quote). Fit variants get genus intervals, except in the
Streptomyces subset (one genus), where pairs are resampled. The page resampled "species clusters" defined by shared
proteins, which this re-run does not have. `*_undefined_share` is the share of
bootstrap draws in which no period had a positive value; those draws are left
out of the period interval.

Usage:
    python -I turn_stats.py PAIR_COUNTS.npz PAIRS.tsv OUT_DIR [draws]
"""
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import turnfit as tf  # noqa: E402

SEED = 266
D, T, C = 0, 1, 2   # type order in pair_counts.npz
GENUS_CAP = 1000
WELL_SAMPLED = 150
NULL_SIMS = 500


def step3(counts):
    """Mean of count(d) / mean(count(d-1), count(d+1)) over d = 9, 12, ..., 69."""
    d = np.arange(9, 70, 3)
    c = np.asarray(counts, dtype=float)
    side = (c[d - 1] + c[d + 1]) / 2
    ok = side > 0
    return float(np.mean(c[d][ok] / side[ok])) if ok.any() else None


def base_stats(p, scan=True):
    """Main statistics from pooled counts p[type, d]."""
    out = {
        "pref_divergent": tf.preference(p[D])[0],
        "pref_tandem": tf.preference(p[T])[0],
        "pref_convergent": tf.preference(p[C])[0],
        "rel_one_turn": tf.relative_frequency(p[D], (11, 12)),
        "rel_1.5_turn": tf.relative_frequency(p[D], (17,)),
        "excess": tf.excess(p[D], p[C])[0],
        "excess_beyond": tf.excess(p[D], p[C], lo=15)[0],
        "excess_tandem": tf.excess(p[T], p[C])[0],
        "step3_divergent": step3(p[D]),
        "step3_tandem": step3(p[T]),
        "step3_convergent": step3(p[C]),
    }
    if scan:
        out["period_div"] = tf.best_period(tf.preference, p[D])[0]
        out["period_excess"] = tf.best_period(tf.excess, p[D], p[C])[0]
    return out


def variant_stats(p):
    """The same statistics under other fit choices: {(statistic, variant): value}."""
    out = {}
    for name, kw in (("deg3", {"degree": 3}), ("deg4", {"degree": 4}), ("deg5", {"degree": 5}),
                     ("free_phase", {"free_phase": True}), ("mult3", {"mult3": True}),
                     ("drop3", {"drop3": True})):
        out[("pref_divergent", name)] = tf.preference(p[D], **kw)[0]
        out[("pref_tandem", name)] = tf.preference(p[T], **kw)[0]
        out[("pref_convergent", name)] = tf.preference(p[C], **kw)[0]
        out[("excess", name)] = tf.excess(p[D], p[C], **kw)[0]
        out[("excess_beyond", name)] = tf.excess(p[D], p[C], lo=15, **kw)[0]
        out[("excess_tandem", name)] = tf.excess(p[T], p[C], **kw)[0]
        if name.startswith("deg"):
            out[("rel_one_turn", name)] = tf.relative_frequency(p[D], (11, 12), degree=kw["degree"])
            out[("rel_1.5_turn", name)] = tf.relative_frequency(p[D], (17,), degree=kw["degree"])
        out[("period_excess", name)] = tf.best_period(tf.excess, p[D], p[C], **kw)[0]
        out[("period_div", name)] = tf.best_period(tf.preference, p[D], **kw)[0]
    out[("rel_one_turn", "no_cosine_bg")] = tf.relative_frequency(p[D], (11, 12), with_cosine=False)
    out[("rel_1.5_turn", "no_cosine_bg")] = tf.relative_frequency(p[D], (17,), with_cosine=False)
    out[("excess_beyond", "from14")] = tf.excess(p[D], p[C], lo=14)[0]
    out[("excess_beyond", "from17")] = tf.excess(p[D], p[C], lo=17)[0]
    out[("period_tandem", "base")] = tf.best_period(tf.preference, p[T])[0]
    return out


def capped(units, weights=None, cap=GENUS_CAP):
    """Pool units[genus, type, d], scaling down any genus with more than `cap`
    divergent + convergent changes of 7-60 bp. `weights` are bootstrap
    multiplicities; the cap applies to each genus before weighting."""
    size = units[:, D, 7:61].sum(axis=1) + units[:, C, 7:61].sum(axis=1)
    scale = np.minimum(1.0, cap / np.maximum(size, 1))
    if weights is not None:
        scale = scale * weights
    return np.tensordot(scale, units.astype(float), axes=1)


def bootstrap(units, fn, draws, rng, pool=None):
    """Percentile interval of fn(pooled counts) when resampling the rows of
    units[unit, type, d] with replacement.

    Returns {key: (lo, hi, share of draws where the value was undefined)}.
    `pool(units, weights)` turns a resample into pooled counts (default: plain sum).
    """
    n = units.shape[0]
    flat = units.reshape(n, -1).astype(float)
    vals = {}
    for _ in range(draws):
        w = np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
        if pool is None:
            pooled = (w @ flat).reshape(units.shape[1:])
        else:
            pooled = pool(units, w)
        for k, v in fn(pooled).items():
            vals.setdefault(k, []).append(np.nan if v is None else v)
    out = {}
    for k, v in vals.items():
        v = np.asarray(v, dtype=float)
        ok = v[~np.isnan(v)]
        lo, hi = (np.percentile(ok, [2.5, 97.5]) if len(ok) else (np.nan, np.nan))
        out[k] = (float(lo), float(hi), float(np.isnan(v).mean()))
    return out


def by_group(counts, labels):
    """Sum counts[pair, ...] within equal labels. Returns (keys, summed)."""
    keys = sorted(set(labels))
    idx = {k: i for i, k in enumerate(keys)}
    out = np.zeros((len(keys),) + counts.shape[1:], dtype=np.int64)
    for i, lab in enumerate(labels):
        out[idx[lab]] += counts[i]
    return keys, out


def null_sim(pooled, sims, rng):
    """Statistics of simulated data with no wave: {stat: (mean, lo, hi)} plus
    the share of simulations whose best excess period falls in 10.8-11.6."""
    mu = np.stack([tf.smooth_expected(pooled[t]) for t in (D, T, C)])
    vals = {}
    for _ in range(sims):
        for k, v in base_stats(rng.poisson(mu).astype(float)).items():
            vals.setdefault(k, []).append(np.nan if v is None else v)
    out = {}
    for k, v in vals.items():
        v = np.asarray(v, dtype=float)
        ok = v[~np.isnan(v)]
        out[k] = (float(ok.mean()), float(np.percentile(ok, 2.5)), float(np.percentile(ok, 97.5)))
    per = np.asarray(vals["period_excess"], dtype=float)
    out["period_excess_in_10.8_11.6_share"] = (float(np.mean((per >= 10.8) & (per <= 11.6))), None, None)
    return out


def main():
    npz, pairs_path, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    draws = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
    z = np.load(npz, allow_pickle=False)
    counts, readings, ids = z["counts"], list(z["readings"]), list(z["pair_ids"])
    with open(pairs_path, newline="") as fh:
        info = {r["pair_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    meta = [info[p] for p in ids]
    genus = [m["genus"] for m in meta]
    phylum = np.array([m["phylum"] for m in meta])
    is_strep = np.array([g == "Streptomyces" for g in genus])
    is_actino = phylum == "Actinomycetota"
    dist = np.array([float(m["dist"]) for m in meta])
    q1, q2, q3 = (float(x) for x in np.percentile(dist, [25, 50, 75]))
    subsets = {
        "all": np.ones(len(ids), bool),
        "Bacteria": np.array([m["domain"] == "Bacteria" for m in meta]),
        "Archaea": np.array([m["domain"] == "Archaea" for m in meta]),
        "Actinomycetota": is_actino,
        "Streptomyces": is_strep,
        "Actinomycetota_not_Streptomyces": is_actino & ~is_strep,
        "all_not_Streptomyces": ~is_strep,
        "all_not_Actinomycetota": ~is_actino,
        "Pseudomonadota": phylum == "Pseudomonadota",
        "Bacillota": phylum == "Bacillota",
        "Bacteroidota": phylum == "Bacteroidota",
        "dist_quarter_1_closest": dist <= q1,
        "dist_quarter_2": (dist > q1) & (dist <= q2),
        "dist_quarter_3": (dist > q2) & (dist <= q3),
        "dist_quarter_4_farthest": dist > q3,
        "dist_up_to_0.2": dist <= 0.2,
        "strict_sisters": np.array([m["strict"] == "1" for m in meta]),
    }
    rng = np.random.default_rng(SEED)
    rows = []
    out_dir.mkdir(parents=True, exist_ok=True)

    def emit(reading, subset, n_pairs, stat, variant, value, unit="", lo=None, hi=None):
        def f(x):
            if x is None or x != x:
                return ""
            return str(int(x)) if stat.startswith(("n_", "genera_well")) else f"{x:.4f}"
        rows.append((reading, subset, str(n_pairs), stat, variant, f(value), unit, f(lo), f(hi)))

    page = readings.index("page_filters")
    for ri, reading in enumerate(readings):
        for subset, mask in subsets.items():
            if reading != "page_filters" and subset != "all":
                continue
            sub = counts[ri][mask].astype(np.int64)
            pooled = sub.sum(axis=0)
            n_pairs = int(mask.sum())
            if min(pooled[D, 7:61].sum(), pooled[C, 7:61].sum()) < 500:
                continue
            main_cell = reading == "page_filters" and subset == "all"
            detailed = main_cell or (reading == "page_filters" and subset == "Streptomyces")
            n_draws = draws if main_cell else max(draws // 3, 100)
            for ti, t in ((D, "divergent"), (T, "tandem"), (C, "convergent")):
                emit(reading, subset, n_pairs, "n_" + t, "base", float(pooled[ti, 4:71].sum()))
            point = base_stats(pooled)
            labels = [g for g, m in zip(genus, mask) if m]
            keys, units_g = by_group(sub, labels)
            for unit, units in (("pair", sub), ("genus", units_g)):
                if unit == "genus" and len(keys) < 20:
                    continue
                ci = bootstrap(units, base_stats, n_draws, rng)
                for stat, v in point.items():
                    emit(reading, subset, n_pairs, stat, "base", v, unit, *ci[stat][:2])
                    if stat.startswith("period"):
                        emit(reading, subset, n_pairs, stat + "_undefined_share", "base", ci[stat][2], unit)
            if reading == "page_filters" and len(keys) >= 20:
                e_cap = tf.excess(*capped(units_g)[[D, C]])[0]
                ci = bootstrap(units_g, lambda p: {"e": tf.excess(p[D], p[C])[0]}, n_draws, rng, pool=capped)
                emit(reading, subset, n_pairs, "excess", "genus_capped", e_cap, "genus", *ci["e"][:2])
            if detailed:
                pv = variant_stats(pooled)
                # resample genera where there are enough of them, else pairs
                unit_v, units_v = ("genus", units_g) if len(keys) >= 20 else ("pair", sub)
                ci_v = bootstrap(units_v, variant_stats, max(draws // 3, 100), rng)
                for (stat, variant), v in pv.items():
                    emit(reading, subset, n_pairs, stat, variant, v, unit_v, *ci_v[(stat, variant)][:2])
                for stat, args in (("pref_divergent", (pooled[D],)), ("pref_tandem", (pooled[T],)),
                                   ("pref_convergent", (pooled[C],)), ("excess", (pooled[D], pooled[C]))):
                    amp, peak = tf.wave(*args)
                    emit(reading, subset, n_pairs, stat, "wave_amplitude", amp)
                    emit(reading, subset, n_pairs, stat, "wave_peak_bp", peak)
                for stat, (mean, lo, hi) in null_sim(pooled, NULL_SIMS, rng).items():
                    emit(reading, subset, n_pairs, stat, "null_sim", mean, "simulation", lo, hi)
            if main_cell:
                well = [(k, u) for k, u in zip(keys, units_g)
                        if min(u[D, 7:61].sum(), u[C, 7:61].sum()) >= WELL_SAMPLED]
                per_genus = [(k, int(u[D, 7:61].sum()), int(u[C, 7:61].sum()), tf.excess(u[D], u[C])[0])
                             for k, u in well]
                emit(reading, subset, n_pairs, "genera_well_sampled", "base", float(len(per_genus)))
                emit(reading, subset, n_pairs, "genera_share_positive", "base",
                     float(np.mean([e > 0 for *_, e in per_genus])))
                ph = {m["genus"]: m["phylum"] for m in meta}
                with open(out_dir / "genus_excess.tsv", "w", newline="\n") as fh:
                    fh.write("genus\tphylum\tpairs\tdivergent_7_60bp\tconvergent_7_60bp\texcess\n")
                    for k, nd, nc, e in sorted(per_genus, key=lambda x: -x[1]):
                        fh.write(f"{k}\t{ph[k]}\t{labels.count(k)}\t{nd}\t{nc}\t{e:.4f}\n")
            print(f"  {reading} / {subset}: {n_pairs} pairs", file=sys.stderr, flush=True)

    with open(out_dir / "fits.tsv", "w", newline="\n") as fh:
        fh.write("reading\tsubset\tpairs\tstatistic\tfit\tvalue\tinterval_unit\tlow\thigh\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    pooled = counts[page].sum(axis=0)
    with open(out_dir / "period_scan.tsv", "w", newline="\n") as fh:
        fh.write("period_bp\tpref_divergent\tloglik_divergent\tpref_tandem\tpref_convergent\t"
                 "excess\tloglik_excess\texcess_deg4\tloglik_excess_deg4\n")
        for per in tf.PERIOD_GRID:
            per = float(per)
            a, ll = tf.preference(pooled[D], period=per)
            e, lle = tf.excess(pooled[D], pooled[C], period=per)
            e4, lle4 = tf.excess(pooled[D], pooled[C], period=per, degree=4)
            fh.write(f"{per:.1f}\t{a:.4f}\t{ll:.2f}\t{tf.preference(pooled[T], period=per)[0]:.4f}\t"
                     f"{tf.preference(pooled[C], period=per)[0]:.4f}\t{e:.4f}\t{lle:.2f}\t"
                     f"{e4:.4f}\t{lle4:.2f}\n")
    with open(out_dir / "relative_frequency.tsv", "w", newline="\n") as fh:
        # *_rel: background = quadratic part of the fit that includes the cosine
        # (the page's "smooth background"); *_rel_deg5: degree-5 fit, no cosine
        fh.write("reading\tsize_bp\t" + "\t".join(f"{t}\t{t}_rel\t{t}_rel_deg5" for t in
                                                  ("divergent", "tandem", "convergent")) + "\n")
        for reading in ("page_filters", "bound_ok"):
            pool_r = counts[readings.index(reading)].sum(axis=0)
            for d in range(4, 71):
                cells = []
                for ti in (D, T, C):
                    c = pool_r[ti].astype(float)
                    cells += [str(int(pool_r[ti, d])), f"{tf.relative_frequency(c, (d,)):.4f}",
                              f"{tf.relative_frequency(c, (d,), degree=5, with_cosine=False):.4f}"]
                fh.write(f"{reading}\t{d}\t" + "\t".join(cells) + "\n")
    print(f"wrote {len(rows)} lines to {out_dir / 'fits.tsv'}; "
          f"pair distance quartiles {q1:.5f} {q2:.5f} {q3:.5f}")


if __name__ == "__main__":
    main()
