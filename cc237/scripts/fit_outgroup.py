"""Per species: the three outgroup tests of page section 3 (see outgroup.py).

Reads the lined-up genomes of the species (align_species.py) and its lined-up
outgroups (align_outgroups.py). The pattern, the scores and the calibration
are those of fit_species.py, main variant, plain model.

Writes
  RESULTS_DIR/outgroup_tests.tsv   one row per species x variant x component x test
  RESULTS_DIR/outgroup_info.tsv    one row per species x variant: counts

Tests (column `test`)
  freq_diff        A: mean projected frequency of improving minus worsening new
                   letters, in the half of SNPs that change fit most
  freq_diff_all    the same over all polarised SNPs
  freq_diff_raw    as freq_diff with the plain frequency (derived / lined up)
  mean_improving, mean_worsening   the two means behind freq_diff
  slope            B: slope of the selection coefficient on the change in fit
  slope_no_error   the same with no allowance for wrongly called ancestral letters
  slope_error_doubled   the same with twice the measured allowance
  error_share      mean measured share of wrongly called ancestral letters
  main variant only, to see how much wrong calling it would take to remove the slope:
  slope_error_disagreement   allowance at least `error_share_disagreement`: the
                   share of SNPs at which both outgroups would be wrong if each
                   were wrong independently as often as it takes to explain how
                   often the two disagree at SNPs
  slope_error_10pct, slope_error_25pct   allowance at least 10% / 25% at every SNP
  ln_mk            C: natural log of the McDonald-Kreitman ratio (n1..n4: fixed
                   improving, fixed worsening, SNP improving, SNP worsening)
component: whole (the pattern) or control_whole (the pattern moved out of
phase by a quarter period, as in section 2).

Variants
  main                  fourfold sites; both outgroups must be lined up, agree,
                        and carry the reference's letters at the codon's other
                        two positions; SNPs with the rarer letter in >= 2 genomes
  first_outgroup_only, second_outgroup_only   one outgroup decides
  next_outgroups        the outgroups ranked 2 and 3 (where a third exists)
  no_codon_check        the outgroup's codon is not compared
  with_singletons       SNPs with the rarer letter in one genome are kept
  dereplicated          near-identical genomes count once
  silent                all silent sites, not only fourfold ones

Usage:
    python -I fit_outgroup.py SPECIES_SETS.tsv ALN_DIR OUT_ALN_DIR RESULTS_DIR [WORKERS] [SPECIES ...] [variants=A,B]

SPECIES are given with underscores for spaces (Prevotella_jejuni). With a
species list or a variants= list only those are run, and the tables are
written as outgroup_tests_partial.tsv and outgroup_info_partial.tsv.
"""
import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fit_species as S  # noqa: E402
import outgroup as O  # noqa: E402
import popfit as F  # noqa: E402
from align_species import slug  # noqa: E402

VARIANTS = {
    "main": {},
    "first_outgroup_only": {"outs": (0,)},
    "second_outgroup_only": {"outs": (1,)},
    "next_outgroups": {"outs": (1, 2)},
    "no_codon_check": {"codon": False},
    "with_singletons": {"kmin": 1},
    "dereplicated": {"derep": True},
    "silent": {"cls": "silent"},
    # by kind of letter change (old letter -> new letter). A<->T and C<->G changes
    # leave the number of G/C letters as it is, so a mutation bias or a gene
    # conversion bias toward G/C cannot act on them.
    "changes_at_cg": {"change": "at_cg"},
    "changes_to_gc": {"change": "to_gc"},
    "changes_to_at": {"change": "to_at"},
}
COMPONENTS = {"whole": (0, 1), "control_whole": (2, 3)}
MIN_SNPS = 200
HEAD = "species\tvariant\tcomponent\ttest\tvalue\tse\tlo\thi\tn1\tn2\tn3\tn4"
INFO = ["species", "variant", "genomes", "p2", "outgroups", "calib", "snps_in_class", "snps_polarised",
        "snps_projectable", "fixed_differences", "sites_compared", "branch_species", "branch_first",
        "branch_second", "all_three_differ", "directed_share", "snps_outgroups_disagree"]


def change_kind(old, new):
    """Kind of a letter change (letters coded A, C, G, T = 0..3): "at_cg" for
    A<->T and C<->G, "to_gc" for A or T -> C or G, "to_at" for C or G -> A or T,
    (every change is one of the three)."""
    old, new = np.asarray(old), np.asarray(new)
    weak_old, weak_new = (old == 0) | (old == 3), (new == 0) | (new == 3)
    return np.where(weak_old == weak_new, "at_cg", np.where(weak_old, "to_gc", "to_at"))


def prepare(calls, starts, cache, derep=False):
    """Site counts, the pattern and the raw scores, exactly as fit_species.py, main variant."""
    if derep:
        calls = calls[F.dereplicate(calls)]
    ref = calls[0]
    n = len(ref)
    cnt, ncalled = F.site_counts(calls)
    nall = (cnt > 0).sum(axis=0)
    usable = (ref < 4) & (ncalled >= np.ceil(F.MIN_CALLED * len(calls)))
    mono_any = (ref < 4) & (nall == 1)
    x = np.stack([(ref == b) & mono_any for b in range(4)])
    R = F.log_ratio(F.cross_counts(x, starts, F.FLANK + 30))
    g = F.fit_waves(R, cache["p2"])
    return {"ref": ref, "cnt": cnt, "nall": nall, "usable": usable, "genomes": len(calls),
            "scores": F.raw_scores(x, starts, g, cache["p2"]), "n_blocks": int((n - 1) // F.BLOCK) + 1}


def calibration(prep, cache, cls, weights):
    """Coefficient c of the raw score at unvaried sites of the class (plain model), and its draws."""
    ref, tabs = prep["ref"], cache["tabs"]
    alt_ok = tabs["syn"] if cls == "silent" else tabs["syn"] & tabs["syn"].all(axis=0)
    pm = np.nonzero(prep["usable"] & (prep["nall"] == 1) & (tabs["strand"] != 0))[0]
    mp, mfirst, msecond = [], [], []
    for b in range(4):
        sel = pm[(ref[pm] != b) & alt_ok[b, pm]]
        mp.append(sel)
        mfirst.append(ref[sel])
        msecond.append(np.full(len(sel), b, dtype=ref.dtype))
    mrows = S.make_rows(np.concatenate(mp), np.concatenate(mfirst), np.concatenate(msecond),
                        prep["scores"], ref, tabs, cls)
    m_ok = (mrows["n5"] < 4) & (mrows["n3"] < 4)
    if m_ok.sum() < S.MIN_CALIB_ROWS:
        return None, None
    return S.regress(mrows, COMPONENTS["whole"], "plain", cls, m_ok, weights, prep["n_blocks"])[:2]


def analyse(species, vname, opts, prep, outs, cache, seed_extra=0):
    """Rows of outgroup_tests.tsv and the info dict for one variant."""
    rng = np.random.default_rng([F.SEED, 3, sum(map(ord, vname)), seed_extra])
    cls = opts.get("cls", "fourfold")
    kmin = opts.get("kmin", F.MIN_MINOR)
    use = list(opts.get("outs", (0, 1)))
    ref, cnt, nall, usable, scores = prep["ref"], prep["cnt"], prep["nall"], prep["usable"], prep["scores"]
    tabs, genes, n_blocks = cache["tabs"], cache["genes"], prep["n_blocks"]
    weights = rng.multinomial(n_blocks, np.full(n_blocks, 1 / n_blocks), size=F.N_BOOT).astype(float)
    info = {"species": species, "variant": vname, "genomes": prep["genomes"], "p2": cache["p2"],
            "outgroups": len(use)}
    c, cdraws = calibration(prep, cache, cls, weights)
    info["calib"] = c if c is not None else float("nan")
    in_cls = tabs["strand"] != 0
    alt_ok = tabs["syn"] if cls == "silent" else tabs["syn"] & tabs["syn"].all(axis=0)

    def outgroup_letters(pos):
        o = outs[use][:, pos].copy()
        if opts.get("codon", True):
            for j, i in enumerate(use):
                o[j][~O.same_codon(outs[i], ref, pos, tabs, genes)] = 4
        return o

    # SNPs: exactly two letters, enough genomes lined up, rarer letter in >= kmin genomes
    order = np.argsort(-cnt, axis=0, kind="stable")
    maj, mnr = order[0], order[1]
    cmaj = np.take_along_axis(cnt, order[:1], axis=0)[0]
    cmin = np.take_along_axis(cnt, order[1:2], axis=0)[0]
    ps = np.nonzero(usable & (nall == 2) & (cmin >= kmin) & in_cls)[0]
    alt = np.where(maj[ps] == ref[ps], mnr[ps], maj[ps])
    ps = ps[alt_ok[alt, ps]]
    info["snps_in_class"] = len(ps)
    o = outgroup_letters(ps)
    anc = O.polarise(maj[ps], mnr[ps], o)
    eps_disagree = None
    if len(use) == 2:
        both = ((o == maj[ps]) | (o == mnr[ps])).all(axis=0)
        dis = float((o[0] != o[1])[both].mean()) if both.any() else float("nan")
        info["snps_outgroups_disagree"] = dis
        if dis < 0.5:
            # each outgroup wrong with chance q, independently: they disagree with chance 2q(1-q)
            q = (1 - np.sqrt(1 - 2 * dis)) / 2
            eps_disagree = float(q * q / (q * q + (1 - q) ** 2))
    keep = anc < 4
    ps, anc = ps[keep], anc[keep]
    der = np.where(anc == maj[ps], mnr[ps], maj[ps])
    if opts.get("change"):
        keep = change_kind(anc, der) == opts["change"]
        ps, anc, der = ps[keep], anc[keep], der[keep]
    k = cnt[der, ps].astype(np.int64)
    n = (cmaj[ps] + cmin[ps]).astype(np.int64)
    info["snps_polarised"] = len(ps)
    info["snps_projectable"] = int((n >= O.PROJECT).sum())

    # fixed differences: the species carries one letter, the outgroup(s) another
    pm = np.nonzero(usable & (nall == 1) & in_cls & alt_ok.any(axis=0))[0]
    om = outgroup_letters(pm)
    called = (om < 4).all(axis=0)
    agree = called & (om == om[0][None, :]).all(axis=0)
    fixed = agree & (om[0] != ref[pm]) & alt_ok[np.minimum(om[0], 3), pm]
    info["sites_compared"] = int(called.sum())
    if len(use) == 2:
        a = int(fixed.sum())
        b = int((called & (om[0] != ref[pm]) & (om[1] == ref[pm])).sum())
        cc = int((called & (om[1] != ref[pm]) & (om[0] == ref[pm])).sum())
        info.update({"branch_species": a, "branch_first": b, "branch_second": cc,
                     "all_three_differ": int((called & (om[0] != ref[pm]) & (om[1] != ref[pm])
                                              & (om[0] != om[1])).sum()),
                     "directed_share": min(1.0, (a + (b + cc) / 2) / (2 * a)) if a else float("nan")})
    pf, of = pm[fixed], om[0][fixed]
    if opts.get("change"):
        keep = change_kind(of, ref[pf]) == opts["change"]
        pf, of = pf[keep], of[keep]
    info["fixed_differences"] = len(pf)
    # how often the outgroups show another letter than the species, by letter pair
    # (gene orientation), measured where the species does not vary
    strand = tabs["strand"]
    e = O.miscall_table(S.orient(ref[pm[agree]], strand[pm[agree]]), S.orient(om[0][agree], strand[pm[agree]]))
    eps = O.miscall_share(e, S.orient(anc, strand[ps]), S.orient(der, strand[ps]))

    rows = []
    if c is None or c <= 0 or len(ps) < MIN_SNPS:
        return rows, info

    def add(comp, test, value, draws=None, counts=()):
        if draws is None:
            se = lo = hi = ""
        else:
            draws = draws[np.isfinite(draws)]
            se, lo, hi = (f"{draws.std(ddof=1):.5g}", f"{np.percentile(draws, 2.5):.5g}",
                          f"{np.percentile(draws, 97.5):.5g}")
        counts = list(counts) + [""] * (4 - len(counts))
        rows.append([species, vname, comp, test, f"{value:.5g}", se, lo, hi] + counts)

    blocks = ps // F.BLOCK
    for comp, kinds in COMPONENTS.items():
        kinds = list(kinds)
        d = c * (scores[kinds][:, der, ps].sum(axis=0) - scores[kinds][:, anc, ps].sum(axis=0)).astype(np.float64)
        dfix = c * (scores[kinds][:, ref[pf], pf].sum(axis=0) - scores[kinds][:, of, pf].sum(axis=0)).astype(np.float64)
        for test, kw in (("freq_diff", {}), ("freq_diff_all", {"top_half": False}), ("freq_diff_raw", {"raw": True})):
            r = O.frequency_difference(n, k, d, blocks, n_blocks, weights, **kw)
            add(comp, test, r["value"], r["draws"], (r["n_improving"], r["n_worsening"]))
            if test == "freq_diff":
                add(comp, "mean_improving", r["mean_improving"])
                add(comp, "mean_worsening", r["mean_worsening"])
        r = O.mk_ratio(dfix, pf // F.BLOCK, d, blocks, n_blocks, weights)
        add(comp, "ln_mk", r["value"], r["draws"], (r["fixed_improving"], r["fixed_worsening"],
                                                    r["snp_improving"], r["snp_worsening"]))
        ok = (n >= O.PROJECT) & (d != 0)
        fits = [("slope", eps), ("slope_no_error", 0 * eps), ("slope_error_doubled", np.minimum(2 * eps, 0.45))]
        if vname == "main":
            if eps_disagree is not None:
                fits.append(("slope_error_disagreement", np.maximum(eps, eps_disagree)))
            fits += [("slope_error_10pct", np.maximum(eps, 0.10)), ("slope_error_25pct", np.maximum(eps, 0.25))]
        for test, e_use in fits:
            fit = O.SelectionFit(n[ok], k[ok], d[ok], e_use[ok])
            fit.fit()
            add(comp, test, fit.slope, fit.draws(blocks[ok], n_blocks, weights) * c / cdraws, (int(ok.sum()),))
        add(comp, "error_share", float(eps[ok].mean()))
        if vname == "main" and eps_disagree is not None:
            add(comp, "error_share_disagreement", eps_disagree)
    return rows, info


def one(job):
    species, aln_dir, out_dir, variants = job
    z = np.load(Path(aln_dir) / (slug(species) + ".npz"))
    outs = np.load(Path(out_dir) / (slug(species) + ".npz"))["outs"]
    calls, starts = z["calls"], z["starts"]
    cache = S.species_cache(calls, starts)
    plain = prepare(calls, starts, cache)
    rows, infos = [], []
    for vname in variants:
        opts = VARIANTS[vname]
        if max(opts.get("outs", (0, 1))) >= len(outs):
            continue
        prep = prepare(calls, starts, cache, derep=True) if opts.get("derep") else plain
        r, info = analyse(species, vname, opts, prep, outs, cache)
        rows += r
        infos.append(info)
    return species, rows, infos


def write(results, rows, infos, suffix=""):
    with open(results / f"outgroup_tests{suffix}.tsv", "w", newline="\n") as fh:
        fh.write(HEAD + "\n")
        for r in rows:
            fh.write("\t".join(str(v) for v in r) + "\n")
    with open(results / f"outgroup_info{suffix}.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(INFO) + "\n")
        for i in infos:
            fh.write("\t".join(f"{i[c]:.4g}" if isinstance(i.get(c), float) else str(i.get(c, ""))
                               for c in INFO) + "\n")


def main():
    listing, aln_dir, out_dir, results = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    chosen = [a.split("=", 1)[1].split(",") for a in sys.argv[6:] if a.startswith("variants=")]
    variants = chosen[0] if chosen else list(VARIANTS)
    only = set(a for a in sys.argv[6:] if not a.startswith("variants="))
    with open(listing, newline="") as fh:
        known = {row["species"] for row in csv.DictReader(fh, delimiter="\t")}
    species = sorted(s for s in known if (Path(out_dir) / (slug(s) + ".npz")).exists()
                     and (not only or slug(s) in only))
    rows, infos = [], []
    with Pool(workers) as pool:
        for s, r, i in pool.imap(one, [(s, aln_dir, out_dir, variants) for s in species]):
            rows += r
            infos += i
            print(f"{s}: {i[0]['snps_polarised']} polarised fourfold SNPs, "
                  f"{i[0]['fixed_differences']} fixed differences", flush=True)
    write(results, rows, infos, "" if not only and not chosen else "_partial")


if __name__ == "__main__":
    main()
