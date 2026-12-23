"""What slope does the method give when the answer is known? (control for section 2)

For every species, keeps the real reference genome, the real genes and the
real record of which genome is lined up where, throws away the real SNPs and
plants made-up ones instead:

  as many SNP sites as the real genomes have, at random positions;
  the new letter is random (a transition two times in three), so it has
  nothing to do with the periodic pattern, while the old letter is the
  reference's own, which follows the pattern as well as any other site does;
  the number of genomes that carry the new letter is drawn from the textbook
  neutral frequency spectrum (chance of k genomes proportional to 1 / k).

Two scenarios:
  old_letter_follows   as described. This is the page's "decaying
                       periodicity", for which the page expects a slope of 1.
  no_relation          the same SNPs, but which of the two letters is the
                       common one is decided by a coin flip. The page expects
                       a slope of 0 when nothing ties allele frequency to fit.

The simulated genomes then go through fit_species.py (variant "main")
unchanged. Each made-up SNP is independent of the others; real SNPs are not.

Writes RESULTS_DIR/decay_sim_slopes.tsv (the columns of species_slopes.tsv
after a `scenario` column) and RESULTS_DIR/decay_sim_summary.tsv (pooled over
the species by random effects, as pool_slopes.py does).

Usage:
    python -I decay_sim.py SPECIES_SETS.tsv ALN_DIR RESULTS_DIR [WORKERS] [SPECIES ...]
"""
import csv
import statistics
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fit_species as S  # noqa: E402
import popfit as F  # noqa: E402
from align_species import slug  # noqa: E402

SEED = 237
SCENARIOS = ("old_letter_follows", "no_relation")
TRANSITION = 2 / 3
CHUNK = 20000


def simulate(calls, rng, scenario):
    """Simulated table of lined-up letters. calls: uint8 [genome, position], 4 = uncalled."""
    ref = calls[0]
    n = len(calls)
    cnt, _ = F.site_counts(calls)
    variable = (ref < 4) & ((cnt > 0).sum(axis=0) >= 2)
    sim = np.where(calls != 4, ref[None, :], 4).astype(np.uint8)
    sites = np.sort(rng.choice(np.nonzero(ref < 4)[0], int(variable.sum()), replace=False))
    k = np.arange(1, n)
    carriers = rng.choice(k, len(sites), p=(1 / k) / (1 / k).sum())
    if scenario == "no_relation":
        flip = rng.random(len(sites)) < 0.5
        carriers = np.where(flip, n - carriers, carriers)
    old = ref[sites]
    step = np.where(rng.random(len(sites)) < TRANSITION, 2, np.where(rng.random(len(sites)) < 0.5, 1, 3))
    new = ((old + step) % 4).astype(np.uint8)
    for a in range(0, len(sites), CHUNK):
        sl = slice(a, a + CHUNK)
        rank = rng.random((len(sites[sl]), n)).argsort(axis=1).argsort(axis=1)
        has_new = rank < carriers[sl, None]                       # [site, genome]
        block = sim[:, sites[sl]]
        block = np.where(has_new.T & (block != 4), new[sl][None, :], block)
        sim[:, sites[sl]] = block
    return sim


def one(job):
    k, species, role, aln_dir = job
    z = np.load(Path(aln_dir) / (slug(species) + ".npz"))
    rows = []
    for j, scenario in enumerate(SCENARIOS):
        rng = np.random.default_rng([SEED, k, j])
        sim = simulate(z["calls"], rng, scenario)
        r, _ = S.fit_alignment(species, role, sim, z["starts"], ["main"])
        rows += [[scenario] + list(x) for x in r]
    return species, rows


def main():
    listing, aln_dir, results = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    only = set(sys.argv[5:])
    roles = {}
    with open(listing, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            roles[row["species"]] = row["role"]
    jobs = [(k, s, roles[s], aln_dir) for k, s in enumerate(sorted(roles))
            if not only or slug(s) in only]
    rows = []
    with Pool(workers) as pool:
        for species, r in pool.imap(one, jobs):
            rows += r
            print(species, flush=True)
    suffix = "" if not only else "_partial"
    head = ("scenario\tspecies\trole\tvariant\tsite_class\tsnp_subset\tmodel\tscale\tcomponent\tsnps\t"
            "pct_better\tceiling\tcalib\tcalib_z\traw\traw_se\tslope\tse\tlo\thi").split("\t")
    with open(results / f"decay_sim_slopes{suffix}.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(head) + "\n")
        for r in rows:
            fh.write("\t".join(str(v) for v in r) + "\n")
    groups = {}
    for r in rows:
        d = dict(zip(head, r))
        if d["snp_subset"] == "all" and float(d["se"]) > 0:
            key = (d["scenario"], d["role"], d["site_class"], d["model"], d["scale"], d["component"])
            groups.setdefault(key, []).append(d)
    with open(results / f"decay_sim_summary{suffix}.tsv", "w", newline="\n") as fh:
        fh.write("scenario\trole\tsite_class\tmodel\tscale\tcomponent\tspecies\tpooled\tse\tlo\thi\t"
                 "median_pct_better\tmedian_ceiling\n")
        for key, ds in sorted(groups.items()):
            pooled, pse, _ = F.random_effects([float(d["slope"]) for d in ds], [float(d["se"]) for d in ds])
            fh.write("\t".join(key) + f"\t{len(ds)}\t{pooled:.4f}\t{pse:.4f}\t{pooled - 1.96 * pse:.4f}\t"
                     f"{pooled + 1.96 * pse:.4f}\t"
                     f"{statistics.median(float(d['pct_better']) for d in ds):.2f}\t"
                     f"{statistics.median(float(d['ceiling']) for d in ds):.4f}\n")


if __name__ == "__main__":
    main()
