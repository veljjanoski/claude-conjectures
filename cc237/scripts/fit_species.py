"""Per species: SNPs, fit to the periodic pattern, and the slope (page section 2).

Reads the lined-up genomes written by align_species.py. For each species and
each VARIANT, builds the site tables, fits the pattern, scores every site
(popfit.py) and runs the regressions. Writes

  RESULTS_DIR/species_slopes.tsv   one row per species x variant x site class x
                                   SNP subset x model x scale x component
  RESULTS_DIR/species_info.tsv     one row per species x variant: genomes,
                                   two-turn period, sites, SNP counts

Columns of species_slopes.tsv
  site_class  silent, intergenic, fourfold (silent sites where all four letters
              give the same amino acid)
  snp_subset  all; AT_or_CG (A<->T and C<->G SNPs only); major_50_70,
              major_70_85, major_85_100 (SNPs by the major allele's frequency, %)
  model       plain: one intercept per SNP type. adjusted: also, per type, the
              letter before and after the site and (coding sites) the gene's GC
              content at third codon positions
  scale       major_allele: the page's wording, "major-allele status was related
              to fit". frequency_weighted: each SNP's fit is first multiplied by
              (major count - minor count) / (major count + minor count).
              Why two: if the older (ancestral) allele follows the pattern as
              strongly as unvaried sites do, the major allele is the older one
              only with probability equal to its frequency x, so the
              major_allele slope tops out near the mean of (2x - 1), given in
              the column `ceiling`, not at 1. The frequency_weighted slope tops
              out near 1. (Both statements assume the textbook neutral
              frequency spectrum; see the unit tests.)
  component   whole (two-turn + one-turn wave), two_turn, one_turn, and the
              same three moved out of phase (control_*)
  snps        SNPs in the regression
  pct_better  share of SNPs at which the better-fitting allele is the major one
  ceiling     mean over these SNPs of (major - minor) / (major + minor)
  calib       coefficient c of the raw score at monomorphic sites
  calib_z     c divided by its bootstrap standard error. In every variant but
              the split ones the pattern is fitted on the same sites, so this
              z is flattering; pool_slopes.py gates on the split_half value.
  raw, raw_se coefficient b of the raw score at SNPs and its standard error
  slope       b / c
  se, lo, hi  bootstrap standard error and 2.5 / 97.5 percentiles of the slope
              (50-kb blocks; one Newton step from the full-sample fit per draw;
              the fitted waves and the period are held fixed)

Choices the page leaves open, as made here (constants in popfit.py):
  - the reference genome counts as one of the sampled genomes;
  - a SNP whose two alleles are equally common has no major allele and is left out;
  - flanking positions count as monomorphic when no lined-up genome differs
    from the reference there, however many genomes are lined up; tested sites
    need MIN_CALLED of the genomes;
  - "silent" is judged in the reference's codon, ignoring a second SNP in the
    same codon; "intergenic" is everything outside pyrodigal's protein-coding
    genes, so it includes RNA genes;
  - one calibration coefficient serves all six letter pairs (variant
    calib_by_pair: one per pair);
  - a regression needs at least MIN_SNPS SNPs and MIN_CALIB_ROWS calibration rows.

Usage:
    python -I fit_species.py SPECIES_SETS.tsv ALN_DIR RESULTS_DIR [WORKERS] [SPECIES ...]
"""
import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import periodicity as P  # noqa: E402
import popfit as F  # noqa: E402
from align_species import slug  # noqa: E402

# name -> settings that differ from the main reading
VARIANTS = {
    "main": {},
    "flank_80": {"flank": 80},
    "flank_300": {"flank": 300},
    "called_90": {"min_called": 0.9},
    "dereplicated": {"derep": True},
    # SNPs with no other variable or poorly lined-up position within ISOLATION bp
    "isolated": {"isolated": True},
    "calib_by_pair": {"by_pair": True},
    # pattern fitted on even 50-kb blocks, tested on odd ones
    "split_half": {"split": True},
    # the same, with a period that the genome does not have: is any slope specific
    # to the 21-22-bp pattern?
    "wrong_period_17": {"split": True, "period": 17.0},
    "wrong_period_26": {"split": True, "period": 26.0},
}
COMPONENTS = {"whole": (0, 1), "two_turn": (0,), "one_turn": (1,),
              "control_whole": (2, 3), "control_two_turn": (2,), "control_one_turn": (3,)}
CALIB_OF = {"control_whole": "whole", "control_two_turn": "two_turn", "control_one_turn": "one_turn"}
CLASSES = ("silent", "intergenic", "fourfold")
FREQ_BINS = {"major_50_70": (0.5, 0.7), "major_70_85": (0.7, 0.85), "major_85_100": (0.85, 1.01)}
SUBSETS = ("all", "AT_or_CG") + tuple(FREQ_BINS)
MODELS = ("plain", "adjusted")
SCALES = ("major_allele", "frequency_weighted")
MIN_SNPS = 200
MIN_CALIB_ROWS = 2000
ISOLATION = 10
P2_MIN_Z = 8.0     # below this the two-turn peak is not trusted to give the period


def orient(letter, strand):
    return np.where(strand > 0, letter, 3 - letter)


def make_rows(pos, first, second, scores, ref, tabs, cls, weight=None):
    """Rows for a regression. `first`/`second`: the two genome-strand letters at
    each position; the row asks whether `first` is "the one" (major allele, or
    the letter present). Rows are re-ordered so that, in gene orientation for
    coding sites and genome orientation otherwise, letter u < letter v."""
    strand = tabs["strand"][pos] if cls != "intergenic" else np.ones(len(pos), dtype=np.int8)
    a, b = orient(first, strand), orient(second, strand)
    swap = a > b
    u, v = np.where(swap, b, a), np.where(swap, a, b)
    y = (~swap).astype(np.float64)
    gu, gv = orient(u, strand), orient(v, strand)
    x = scores[:, gu, pos] - scores[:, gv, pos]              # [kind, row]
    typ = np.array([[-1, 0, 1, 2], [0, -1, 3, 4], [1, 3, -1, 5], [2, 4, 5, -1]])[u, v]
    n = len(ref)
    left, right = ref[np.maximum(pos - 1, 0)], ref[np.minimum(pos + 1, n - 1)]
    n5 = np.where(strand > 0, left, np.where(right < 4, 3 - right, 4))
    n3 = np.where(strand > 0, right, np.where(left < 4, 3 - left, 4))
    gc3 = tabs["gc3"][tabs["gene"][pos]] if cls != "intergenic" else np.zeros(len(pos))
    return {"pos": pos, "y": y, "x": x, "typ": typ, "n5": n5, "n3": n3, "gc3": gc3,
            "at_cg": (u + v) == 3,
            "w": np.ones(len(pos)) if weight is None else np.asarray(weight, dtype=np.float64)}


def design(rows, model, cls, keep, x):
    """The regression design: one intercept per SNP type; in the adjusted model
    also, per type, the letter before and the letter after the site and (coding
    sites) the gene's GC content at third codon positions; then the score x."""
    typ = rows["typ"][keep]
    if model == "plain":
        return F.CellDesign(typ, np.eye(6), [x], [np.ones((6, 1))])
    n5, n3 = rows["n5"][keep], rows["n3"][keep]
    cell = typ * 16 + n5 * 4 + n3
    C = np.zeros((96, 6 + 36))
    T = np.zeros((96, 6))
    for t in range(6):
        for a in range(4):
            for b in range(4):
                q = t * 16 + a * 4 + b
                C[q, t] = 1
                T[q, t] = 1
                if a:
                    C[q, 6 + t * 6 + (a - 1)] = 1
                if b:
                    C[q, 6 + t * 6 + 3 + (b - 1)] = 1
    if cls == "intergenic":
        return F.CellDesign(cell, C, [x], [np.ones((96, 1))])
    g = np.nan_to_num(rows["gc3"][keep] - np.nanmean(rows["gc3"][keep]))
    return F.CellDesign(cell, C, [g, x], [T, np.ones((96, 1))])


def regress(rows, kinds, model, cls, keep, weights_blocks, n_blocks, scale=None, by_pair=False):
    """Coefficient of the summed raw score, plus its bootstrap draws.

    scale: optional per-row multiplier of the score (the frequency weight, or
    the per-pair calibration). by_pair: one coefficient per letter pair
    (plain model only); returns the six coefficients and no draws.
    """
    x = rows["x"][list(kinds)].sum(axis=0)[keep].astype(np.float64)
    if scale is not None:
        x = x * scale[keep]
    y = rows["y"][keep]
    if by_pair:
        d = F.CellDesign(rows["typ"][keep], np.eye(6), [x], [np.eye(6)])
        return d.fit(y)[-6:], None, x, y
    d = design(rows, model, cls, keep, x)
    beta = d.fit(y)
    G, H = d.block_pieces(y, beta, rows["pos"][keep] // F.BLOCK, n_blocks)
    draws = F.one_step_all(beta, G, H, weights_blocks, d.k - 1)
    return beta[-1], draws, x, y


def near_trouble(bad, starts, reach=ISOLATION):
    """True where another `bad` position lies within `reach` bp (same contig)."""
    n = len(bad)
    c = np.concatenate(([0], np.cumsum(bad.astype(np.int64))))
    i = np.arange(n)
    contig = np.searchsorted(starts, i, side="right") - 1
    lo = np.maximum(i - reach, starts[contig])
    ends = np.concatenate((starts[1:], [n]))
    hi = np.minimum(i + reach + 1, ends[contig])
    return (c[hi] - c[lo] - bad) > 0


def run_variant(species, role, calls, starts, vname, opts, cache, keep_rows=False):
    rng = np.random.default_rng([F.SEED, sum(map(ord, vname))])
    flank = opts.get("flank", F.FLANK)
    min_called = opts.get("min_called", F.MIN_CALLED)
    full = vname == "main"
    if opts.get("derep"):
        calls = calls[F.dereplicate(calls)]
    ref = calls[0]
    n = len(ref)
    n_genomes = len(calls)
    cnt, ncalled = F.site_counts(calls)
    nall = (cnt > 0).sum(axis=0)
    usable = (ref < 4) & (ncalled >= np.ceil(min_called * n_genomes))
    mono_any = (ref < 4) & (nall == 1)                      # flanks and pattern: no variation seen
    block = np.arange(n) // F.BLOCK
    n_blocks = int(block.max()) + 1
    x = np.stack([(ref == b) & mono_any for b in range(4)])
    xfit = x & (block % 2 == 0) if opts.get("split") else x
    R = F.log_ratio(F.cross_counts(xfit, starts, flank + 30))
    p2 = opts.get("period", cache["p2"])
    g = F.fit_waves(R, p2, flank=flank)
    scores = F.raw_scores(x, starts, g, p2, flank=flank)
    tabs, covered = cache["tabs"], cache["covered"]
    test_ok = (block % 2 == 1) if opts.get("split") else np.ones(n, dtype=bool)

    # SNPs: exactly two letters, enough genomes, rarer allele in >= MIN_MINOR, no tie
    snp = usable & (nall == 2) & test_ok
    order = np.argsort(-cnt, axis=0, kind="stable")
    maj, mnr = order[0], order[1]
    cmaj = np.take_along_axis(cnt, order[:1], axis=0)[0]
    cmin = np.take_along_axis(cnt, order[1:2], axis=0)[0]
    snp &= (cmin >= F.MIN_MINOR) & (cmaj > cmin)
    if opts.get("isolated"):
        snp &= ~near_trouble((ref < 4) & ((nall >= 2) | ~usable), starts)
    mono = usable & (nall == 1) & test_ok
    weights = rng.multinomial(n_blocks, np.full(n_blocks, 1 / n_blocks), size=F.N_BOOT).astype(float)

    out, info = [], {"genomes": n_genomes, "p2": p2, "ref_bp": int((ref < 4).sum()),
                     "usable_bp": int(usable.sum()), "snps_all": int(snp.sum())}
    for cls in CLASSES:
        if cls == "intergenic":
            in_cls = covered == 0
            alt_ok = np.broadcast_to(in_cls, (4, n))
        else:
            in_cls = tabs["strand"] != 0
            alt_ok = tabs["syn"] if cls == "silent" else tabs["syn"] & tabs["syn"].all(axis=0)
        ps = np.nonzero(snp & in_cls)[0]
        alt = np.where(maj[ps] == ref[ps], mnr[ps], maj[ps])
        ok = alt_ok[alt, ps]
        ps = ps[ok]
        tot = (cmaj[ps] + cmin[ps]).astype(np.float64)
        srows = make_rows(ps, maj[ps], mnr[ps], scores, ref, tabs, cls,
                          weight=(cmaj[ps] - cmin[ps]) / tot)
        srows["freq"] = cmaj[ps] / tot
        mp, mfirst, msecond = [], [], []
        pm = np.nonzero(mono & in_cls)[0]
        for b in range(4):
            sel = pm[(ref[pm] != b) & alt_ok[b, pm]]
            mp.append(sel)
            mfirst.append(ref[sel])
            msecond.append(np.full(len(sel), b, dtype=ref.dtype))
        mrows = make_rows(np.concatenate(mp), np.concatenate(mfirst), np.concatenate(msecond),
                          scores, ref, tabs, cls)
        info[f"snps_{cls}"] = len(ps)
        info[f"mono_rows_{cls}"] = len(mrows["pos"])
        s_ok = (srows["n5"] < 4) & (srows["n3"] < 4)
        m_ok = (mrows["n5"] < 4) & (mrows["n3"] < 4)
        info[f"calib_rows_{cls}"] = int(m_ok.sum())
        if keep_rows:           # row-level values, for compare_recount.py
            info[f"rows_{cls}"] = {
                "pos": srows["pos"][s_ok], "major": maj[srows["pos"][s_ok]],
                "minor": mnr[srows["pos"][s_ok]], "y": srows["y"][s_ok],
                "x": srows["x"][[0, 1]].sum(axis=0)[s_ok], "xc": srows["x"][[2, 3]].sum(axis=0)[s_ok]}
        if cls == "fourfold" and not full:
            continue
        for subset in SUBSETS:
            if subset != "all" and (not full or (subset in FREQ_BINS and cls == "fourfold")):
                continue
            sk, mk = s_ok, m_ok
            if subset == "AT_or_CG":
                sk, mk = sk & srows["at_cg"], mk & mrows["at_cg"]
            elif subset in FREQ_BINS:
                lo, hi = FREQ_BINS[subset]
                sk = sk & (srows["freq"] >= lo) & (srows["freq"] < hi)
            if sk.sum() < MIN_SNPS or mk.sum() < MIN_CALIB_ROWS:
                continue
            for model in MODELS:
                if model == "adjusted" and (cls == "fourfold" or subset != "all" or opts.get("by_pair")):
                    continue
                calib = {}
                for comp in ("whole", "two_turn", "one_turn"):
                    if opts.get("by_pair"):
                        c6, _, _, _ = regress(mrows, COMPONENTS[comp], model, cls, mk, weights,
                                              n_blocks, by_pair=True)
                        calib[comp] = (c6, None)
                    else:
                        calib[comp] = regress(mrows, COMPONENTS[comp], model, cls, mk, weights, n_blocks)[:2]
                for comp, kinds in COMPONENTS.items():
                    c, cdraws = calib[CALIB_OF.get(comp, comp)]
                    for scale in SCALES:
                        if scale == "frequency_weighted" and subset in FREQ_BINS:
                            continue
                        mult = srows["w"] if scale == "frequency_weighted" else None
                        if opts.get("by_pair"):          # fit = c[pair] x score; the slope is b itself
                            per_row = c[srows["typ"]]
                            mult = per_row if mult is None else mult * per_row
                            c_use, cd = 1.0, np.ones(F.N_BOOT)
                        else:
                            c_use, cd = c, cdraws
                        b, bdraws, xs, ys = regress(srows, kinds, model, cls, sk, weights, n_blocks,
                                                    scale=mult)
                        slope, draws = b / c_use, bdraws / cd
                        nz = xs != 0
                        better = ((xs[nz] > 0) == (ys[nz] > 0.5)).mean() * 100 if nz.any() else np.nan
                        calib_txt = "by_pair" if opts.get("by_pair") else f"{c:.5g}"
                        calib_z = "" if opts.get("by_pair") else f"{c / cdraws.std(ddof=1):.1f}"
                        out.append([species, role, vname, cls, subset, model, scale, comp, int(sk.sum()),
                                    f"{better:.2f}", f"{srows['w'][sk].mean():.4f}", calib_txt, calib_z,
                                    f"{b:.5g}", f"{bdraws.std(ddof=1):.5g}",
                                    f"{slope:.4f}", f"{draws.std(ddof=1):.4f}",
                                    f"{np.percentile(draws, 2.5):.4f}", f"{np.percentile(draws, 97.5):.4f}"])
    return out, info


def one(job):
    species, role, aln_dir, variants = job
    z = np.load(Path(aln_dir) / (slug(species) + ".npz"))
    return fit_alignment(species, role, z["calls"], z["starts"], variants)


def species_cache(calls, starts):
    """Period, genes and codon tables of a reference (row 0 of `calls`)."""
    ref = calls[0]
    bounds = list(starts) + [len(ref)]          # every contig is followed by one N
    contigs = [("c", ref[s: e - 1]) for s, e in zip(bounds[:-1], bounds[1:])]
    same, valid, tot = P.pair_counts(contigs)
    m = P.measure(P.autocorrelation(same, valid, tot))
    band = P.TWO_TURN_BAND
    # the pattern's period: the two-turn peak when it is a clear peak, otherwise
    # twice the one-turn period (the page says most of its species qualified on
    # the one-turn peak alone)
    clear = m["z2_long"] >= P2_MIN_Z and band[0] + 0.011 < m["p2"] < band[1] - 0.011
    p2 = m["p2"] if clear else 2 * m["p1_free"]
    genes, covered = F.predict_genes(ref, starts)
    return {"p2": p2, "tabs": F.codon_tables(ref, genes, covered), "covered": covered,
            "genes": genes, "m": m, "clear": clear}


def fit_alignment(species, role, calls, starts, variants):
    """All rows of species_slopes.tsv and species_info.tsv for one table of lined-up genomes."""
    cache = species_cache(calls, starts)
    m, genes, clear = cache["m"], cache["genes"], cache["clear"]
    rows, infos = [], []
    for vname in variants:
        r, info = run_variant(species, role, calls, starts, vname, VARIANTS[vname], cache)
        rows += r
        info.update({"species": species, "role": role, "variant": vname, "genes": len(genes),
                     "z2_long": m["z2_long"], "z1_free": m["z1_free"],
                     "period_from": "two_turn_peak" if clear else "twice_one_turn"})
        infos.append(info)
    return rows, infos


def main():
    listing, aln_dir, results = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    only = set(sys.argv[5:])
    roles = {}
    with open(listing, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            roles[row["species"]] = row["role"]
    jobs = [(s, roles[s], aln_dir, list(VARIANTS)) for s in sorted(roles)
            if not only or slug(s) in only]
    rows, infos = [], []
    with Pool(workers) as pool:
        for r, i in pool.imap(one, jobs):
            rows += r
            infos += i
            print(f"{i[0]['species']}: {i[0]['genomes']} genomes, {i[0]['snps_silent']} silent SNPs",
                  flush=True)
    suffix = "" if not only else "_partial"
    with open(results / f"species_slopes{suffix}.tsv", "w", newline="\n") as fh:
        fh.write("species\trole\tvariant\tsite_class\tsnp_subset\tmodel\tscale\tcomponent\tsnps\t"
                 "pct_better\tceiling\tcalib\tcalib_z\traw\traw_se\tslope\tse\tlo\thi\n")
        for r in rows:
            fh.write("\t".join(str(v) for v in r) + "\n")
    cols = ["species", "role", "variant", "genomes", "p2", "period_from", "z2_long", "z1_free", "genes", "ref_bp",
            "usable_bp", "snps_all", "snps_silent", "snps_intergenic", "snps_fourfold",
            "mono_rows_silent", "mono_rows_intergenic", "mono_rows_fourfold"]
    with open(results / f"species_info{suffix}.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for i in infos:
            fh.write("\t".join(f"{i[c]:.4g}" if isinstance(i[c], float) else str(i[c]) for c in cols) + "\n")


if __name__ == "__main__":
    main()
