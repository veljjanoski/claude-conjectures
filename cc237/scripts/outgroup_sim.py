"""What do the outgroup tests give when the answer is known? (control for section 3)

As decay_sim.py: keeps each species' real reference genome, real genes and
the real record of which genome (and which outgroup) is lined up where, and
replaces everything that varies by made-up changes whose cause is known.

Made-up SNPs: as many sites as the real genomes have, at random positions;
the old letter is the reference's own, the new letter is random (a transition
two times in three). Made-up changes between species: at random fourfold
sites, at the rate at which the real species differs from its two outgroups
(`branch_species / sites_compared` of outgroup_info.tsv).

Scenarios
  decay                    nothing favours any letter. A SNP's new letter is
                           in k genomes with chance proportional to 1 / k. All
                           changes between species happened in the species
                           itself. Expected: frequency difference 0, slope 0,
                           McDonald-Kreitman ratio 1.
  decay_outgroups_changed  the same, but half of the changes between species
                           happened in the outgroups' common ancestor instead
                           (the outgroups then show a new letter, also at some
                           SNP sites). Nothing favours any letter here either.
  decay_outgroups_noisy    as decay, but at every SNP site each outgroup, on its
                           own, shows the new letter with one fixed chance.
                           The chance is set so that the two outgroups disagree
                           at SNPs as often as the real ones do
                           (`snps_outgroups_disagree` of outgroup_info.tsv).
  decay_snps_shared        as decay, but SNPs are shared with the outgroups:
                           each outgroup, on its own and with chance `mix`,
                           carries a letter drawn from the species' own genomes
                           at that site (so the new letter with chance equal to
                           its frequency), and the old letter otherwise. `mix`
                           is set so that the outgroups disagree at SNPs as
                           often as the real ones do (1 if even that is not
                           enough). This is the case of related species that
                           still exchange DNA, where "the letter the outgroups
                           carry" is a poor guide to which letter is old.
  selection                every new letter has the selection coefficient
                           gamma = SELECTION_SLOPE x (its change in fit): SNP
                           sites, the number of genomes with the new letter,
                           and changes in the species are all drawn from the
                           textbook formulas for that gamma. Expected slope:
                           SELECTION_SLOPE.

The simulated tables then go through fit_outgroup.analyse (variant "main")
unchanged, with the real genes and the real period. The two scenarios with
unreliable outgroups are also analysed with the first outgroup alone
(variant "first_outgroup_only"): an effect that comes from wrong calls should
grow when one outgroup decides instead of two. For the scenario
"selection" they also go through fit_species.py (variant "main"), to see
what the slope of section 2 is when selection is known to act.

Writes RESULTS_DIR/outgroup_sim.tsv, outgroup_sim_info.tsv and
outgroup_sim_section2.tsv.

Usage:
    python -I outgroup_sim.py SPECIES_SETS.tsv ALN_DIR OUT_ALN_DIR RESULTS_DIR [WORKERS] [SPECIES ...] [draw=N] [scenarios=A,B]

draw=N (1, 2, ...) repeats the made-up cases with other random numbers and
writes outgroup_sim_drawN.tsv and outgroup_sim_info_drawN.tsv; without it the
main draw is made. scenarios= limits the run to the cases named.
"""
import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fit_outgroup as B  # noqa: E402
import fit_species as S  # noqa: E402
import outgroup as O  # noqa: E402
import popfit as F  # noqa: E402
from align_species import slug  # noqa: E402

SEED = 2373
SCENARIOS = ("decay", "decay_outgroups_changed", "decay_outgroups_noisy", "decay_snps_shared", "selection")
UNRELIABLE = ("decay_outgroups_noisy", "decay_snps_shared")
TRANSITION = 2 / 3
SELECTION_SLOPE = 1.0
OVERSAMPLE = 4          # candidates drawn per change wanted, when changes are accepted by chance
CHUNK = 20000


def new_letters(old, rng):
    step = np.where(rng.random(len(old)) < TRANSITION, 2, np.where(rng.random(len(old)) < 0.5, 1, 3))
    return ((old + step) % 4).astype(np.uint8)


def accept(weight, wanted, rng):
    """Indices of about `wanted` candidates, each kept with chance proportional to weight."""
    keep = np.nonzero(rng.random(len(weight)) < weight / weight.max())[0]
    return keep[:wanted]


def mix_for(disagree, x):
    """Chance `mix` at which two outgroups that each show the new letter with
    chance mix * x (x: the new letter's frequency at each SNP) disagree at the
    share `disagree` of SNPs. 1 if no mix reaches it."""
    share = lambda m: float((2 * m * x * (1 - m * x)).mean())   # noqa: E731
    if share(1.0) <= disagree:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if share(mid) < disagree else (lo, mid)
    return (lo + hi) / 2


def simulate(calls, outs, fourfold, rng, scenario, fixed_rate, fit_change=None, disagree=0.0):
    """Simulated tables: (species genomes [genome, position], two outgroups [2, position]).

    fourfold: bool per position. fit_change(pos, old, new): the change in fit of
    putting `new` where the reference has `old` (needed for "selection").
    disagree: share of SNPs at which the two outgroups should disagree (the two
    scenarios that make outgroups unreliable at SNP sites)."""
    ref = calls[0]
    n = len(calls)
    cnt, _ = F.site_counts(calls)
    n_snp = int(((ref < 4) & ((cnt > 0).sum(axis=0) >= 2)).sum())
    sim = np.where(calls != 4, ref[None, :], 4).astype(np.uint8)
    out = np.where(outs[:2] != 4, ref[None, :], 4).astype(np.uint8)
    four = np.nonzero(fourfold & (ref < 4))[0]
    n_fixed = int(round(fixed_rate * len(four)))
    n_out = n_fixed // 2 if scenario == "decay_outgroups_changed" else 0
    n_in = n_fixed - n_out
    selected = scenario == "selection"

    # changes in the species itself: every genome gets the new letter
    cand = rng.choice(four, min(len(four), n_in * (OVERSAMPLE if selected else 1)), replace=False)
    new = new_letters(ref[cand], rng)
    if selected:
        g = SELECTION_SLOPE * fit_change(cand, ref[cand], new)
        with np.errstate(divide="ignore", invalid="ignore"):
            u = np.where(np.abs(g) < 1e-9, 1.0, g / (1 - np.exp(-g)))      # chance of taking over
        keep = accept(u, n_in, rng)
        cand, new = cand[keep], new[keep]
    p_in = cand
    sim[:, p_in] = np.where(sim[:, p_in] != 4, new[None, :], 4)

    # changes in the outgroups' common ancestor: both outgroups get the new letter
    if n_out:
        p_out = rng.choice(np.setdiff1d(four, p_in), n_out, replace=False)
        out[:, p_out] = np.where(out[:, p_out] != 4, new_letters(ref[p_out], rng)[None, :], 4)

    # SNPs
    free = np.setdiff1d(np.nonzero(ref < 4)[0], p_in)
    sites = rng.choice(free, min(len(free), n_snp * (OVERSAMPLE if selected else 1)), replace=False)
    old = ref[sites]
    new = new_letters(old, rng)
    k = np.arange(1, n)
    if selected:
        g = np.clip(SELECTION_SLOPE * fit_change(sites, old, new), O.GRID[0], O.GRID[-1])
        gi = np.rint((g - O.GRID[0]) / O.GAMMA_STEP).astype(np.int64)
        table = O.spectrum(n, O.GRID)                       # [gamma, k]
        keep = accept(table.sum(axis=1)[gi], n_snp, rng)
        sites, old, new, gi = sites[keep], old[keep], new[keep], gi[keep]
        carriers = np.zeros(len(sites), dtype=np.int64)
        for a in range(0, len(sites), CHUNK):
            cdf = np.cumsum(table[gi[a: a + CHUNK]], axis=1)
            carriers[a: a + CHUNK] = (rng.random(len(cdf))[:, None] * cdf[:, -1:] > cdf).sum(axis=1) + 1
    else:
        carriers = rng.choice(k, len(sites), p=(1 / k) / (1 / k).sum())
    order = np.argsort(sites)
    sites, new, carriers = sites[order], new[order], carriers[order]
    for a in range(0, len(sites), CHUNK):
        sl = slice(a, a + CHUNK)
        rank = rng.random((len(sites[sl]), n)).argsort(axis=1).argsort(axis=1)
        has_new = rank < carriers[sl, None]                       # [site, genome]
        block = sim[:, sites[sl]]
        sim[:, sites[sl]] = np.where(has_new.T & (block != 4), new[sl][None, :], block)

    # outgroups that are unreliable at SNP sites
    if scenario in UNRELIABLE:
        x = carriers / n
        if scenario == "decay_outgroups_noisy":
            chance = np.full(len(sites), (1 - np.sqrt(1 - 2 * min(disagree, 0.5))) / 2)
        else:
            counted = (carriers >= F.MIN_MINOR) & (carriers <= n - F.MIN_MINOR)
            chance = mix_for(disagree, x[counted]) * x
        for j in range(2):
            shows_new = rng.random(len(sites)) < chance
            out[j, sites] = np.where(shows_new & (out[j, sites] != 4), new, out[j, sites])
    return sim, out


def one(job):
    idx, species, aln_dir, out_dir, fixed_rate, disagree, draw, scenarios = job
    extra = [draw] if draw else []          # draw 0 is the main draw; others repeat it with new random numbers
    z = np.load(Path(aln_dir) / (slug(species) + ".npz"))
    outs = np.load(Path(out_dir) / (slug(species) + ".npz"))["outs"]
    calls, starts = z["calls"], z["starts"]
    cache = S.species_cache(calls, starts)
    tabs = cache["tabs"]
    fourfold = (tabs["strand"] != 0) & tabs["syn"].all(axis=0)
    # the change in fit of any new letter, on the genome with nothing varying
    base = B.prepare(np.where(calls != 4, calls[0][None, :], 4).astype(np.uint8), starts, cache)
    rng = np.random.default_rng([SEED, idx])
    weights = rng.multinomial(base["n_blocks"], np.full(base["n_blocks"], 1 / base["n_blocks"]),
                              size=F.N_BOOT).astype(float)
    c, _ = B.calibration(base, cache, "fourfold", weights)
    whole = base["scores"][[0, 1]].sum(axis=0)
    fit_change = lambda pos, old, new: c * (whole[new, pos] - whole[old, pos]).astype(np.float64)   # noqa: E731
    rows, infos, sec2 = [], [], []
    for j, scenario in enumerate(SCENARIOS):
        if scenario not in scenarios:
            continue
        rng = np.random.default_rng([SEED, idx, j] + extra)
        sim, out = simulate(calls, outs, fourfold, rng, scenario, fixed_rate, fit_change, disagree)
        prep = B.prepare(sim, starts, cache)
        variants = ["main"] + (["first_outgroup_only"] if scenario in UNRELIABLE else [])
        for v in variants:
            r, info = B.analyse(species, v, B.VARIANTS[v], prep, out, cache, seed_extra=j + 1 + 100 * draw)
            rows += [[scenario] + x for x in r]
            info["scenario"] = scenario
            infos.append(info)
        if scenario == "selection":
            r2, _ = S.fit_alignment(species, "periodic", sim, starts, ["main"])
            sec2 += [[scenario] + list(x) for x in r2 if x[4] == "all" and x[7] in ("whole", "control_whole")]
    return species, rows, infos, sec2


def main():
    listing, aln_dir, out_dir, results = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    opts = dict(a.split("=", 1) for a in sys.argv[6:] if "=" in a)
    only = set(a for a in sys.argv[6:] if "=" not in a)
    draw = int(opts.get("draw", 0))
    scenarios = tuple(opts["scenarios"].split(",")) if "scenarios" in opts else SCENARIOS
    with open(listing, newline="") as fh:
        known = sorted({row["species"] for row in csv.DictReader(fh, delimiter="\t")})
    rate = {}
    with open(results / "outgroup_info.tsv", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["variant"] == "main":
                rate[row["species"]] = (int(row["branch_species"]) / int(row["sites_compared"]),
                                        float(row["snps_outgroups_disagree"]))
    jobs = [(i, s, aln_dir, out_dir) + rate[s] + (draw, scenarios) for i, s in enumerate(known)
            if s in rate and (not only or slug(s) in only)]
    rows, infos, sec2 = [], [], []
    with Pool(workers) as pool:
        for s, r, i, r2 in pool.imap(one, jobs):
            rows += r
            infos += i
            sec2 += r2
            print(s, flush=True)
    suffix = ("" if not only else "_partial") + (f"_draw{draw}" if draw else "")
    with open(results / f"outgroup_sim{suffix}.tsv", "w", newline="\n") as fh:
        fh.write("scenario\t" + B.HEAD + "\n")
        for r in rows:
            fh.write("\t".join(str(v) for v in r) + "\n")
    cols = ["scenario"] + B.INFO
    with open(results / f"outgroup_sim_info{suffix}.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for i in infos:
            fh.write("\t".join(f"{i[c]:.4g}" if isinstance(i.get(c), float) else str(i.get(c, ""))
                               for c in cols) + "\n")
    if "selection" not in scenarios:
        return
    with open(results / f"outgroup_sim_section2{suffix}.tsv", "w", newline="\n") as fh:
        fh.write("scenario\tspecies\trole\tvariant\tsite_class\tsnp_subset\tmodel\tscale\tcomponent\tsnps\t"
                 "pct_better\tceiling\tcalib\tcalib_z\traw\traw_se\tslope\tse\tlo\thi\n")
        for r in sec2:
            fh.write("\t".join(str(v) for v in r) + "\n")


if __name__ == "__main__":
    main()
