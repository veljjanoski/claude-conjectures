"""Do new letters that improve the fit do better than new letters that worsen it? (page section 3)

The page's second analysis cannot tell selection from a pattern that is
simply wearing away, because it does not know which of a SNP's two letters is
the new one. Its third analysis does: it lines up two related species
("outgroups") and takes the letter they carry as the old (ancestral) one, the
other as the new (derived) one. It then reports three things for eight
species, at fourfold sites (third codon positions where every letter gives
the same amino acid):

  A. new letters that improve the fit reach a higher mean frequency than new
     letters that worsen it, "in the half of SNPs that change fit most";
  B. "the estimated selection coefficient rises with fit" (pooled slope 1.31);
  C. changes that improve the fit are commoner among fixed differences between
     species than among SNPs within one ("McDonald-Kreitman ratio" 1.37).

The page gives no formulas. This file is this re-run's own reading; every
open choice is a named constant or an argument.

Terms
-----
derived letter   at a SNP, the letter the outgroups do not carry (the new one).
change in fit    fit of the derived letter minus fit of the ancestral letter,
                 with "fit" exactly as in popfit.py (raw score x calibration
                 c), so it is in units of the log-odds with which unvaried
                 sites follow the pattern.
improving        a change in fit above zero. worsening: below zero.
fixed difference a site where every lined-up genome of the species carries one
                 letter and the outgroups carry another.

A. Frequency difference
-----------------------
Each SNP's count of derived letters is projected to a sample of PROJECT
genomes (the page: ten): the chance of seeing j derived letters among PROJECT
genomes drawn from those lined up, j = 1 .. PROJECT - 1. The mean frequency
of a class of SNPs is the mean of j / PROJECT over those chances. Reported:
mean frequency of improving minus mean frequency of worsening changes, among
SNPs whose change in fit is at least the median in size.

B. Selection slope
------------------
For a new letter with scaled selection coefficient gamma in a population of
constant size, the textbook chance of finding it in j of m sampled genomes is
proportional to

    m / (j (m - j)) x (1 - exp(-gamma) x M(j, m, gamma)) / (1 - exp(-gamma))

with M Kummer's function 1F1 (it is 1 / j when gamma = 0). In the same model
a site at equilibrium carries the favoured letter with log-odds gamma, the
unit in which fit is measured. So if selection alone kept the pattern in
place, gamma would equal the change in fit: a slope of 1. If the pattern is
only wearing away, gamma does not depend on fit: a slope of 0.

Fitted by maximum likelihood, per species, on the counts projected to PROJECT
genomes as in A:

    gamma of a SNP = slope x (its change in fit)
    chance of j derived letters = base_j x tilt_j(gamma) / (sum over j)

where tilt_j(gamma) is the formula above divided by its value at gamma = 0,
and base_j, one free number per j, is the spectrum of a SNP that does not
change fit. The free base takes up everything that acts on all SNPs alike:
population growth, population structure, the rule that the rarer letter must
be in at least two genomes.

A share eps of SNPs has its ancestral letter called wrongly. A wrongly called
SNP seen with j derived letters and change in fit D is really one with m - j
derived letters and change -D; how many of those there are, relative to SNPs
really at +D, is taken from the observed counts on either side of zero in
RHO_BINS bins of |D|. eps is not fitted. It is measured where the species
does not vary (the page: "polarization error ... was estimated at monomorphic
sites"): for a SNP called "old letter y, new letter x", the share of unvaried
sites with the species' letter x at which the outgroups show y. This assumes
that SNP sites change as fast as unvaried sites; they probably change faster,
so the fit is repeated with eps doubled, and with eps = 0.

C. McDonald-Kreitman ratio
--------------------------
(improving / worsening among fixed differences) divided by (improving /
worsening among SNPs). For a fixed difference the direction of the change
must be known. With two outgroups it is taken as "outgroups' letter -> the
species' letter" when both outgroups agree. That is right when the species
is not the odd one out of the three, and partly wrong when the two outgroups
are each other's closest relatives; `directed_share` in the info table
estimates how many fixed differences are directed correctly, from the three
branch lengths, assuming a constant rate of change.

All intervals come from 50-kb blocks of the reference, as in popfit.py.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln, hyp1f1

PROJECT = 10                  # sample size that counts are projected to (page: ten)
GAMMA_STEP = 0.05             # grid on which the spectrum is tabulated
GAMMA_MAX = 15.0
RHO_BINS = 10
FD_STEP = 1e-2                # step of the numerical derivatives (in scaled parameters)

GRID = np.round(np.arange(-GAMMA_MAX, GAMMA_MAX + GAMMA_STEP / 2, GAMMA_STEP), 10)


# ---------------------------------------------------------------- spectrum

def spectrum(n, gammas):
    """Relative chance of k = 1 .. n-1 derived letters among n genomes.

    Returns array [len(gammas), n - 1]; not normalised.
    """
    g = np.asarray(gammas, dtype=np.float64)[:, None]
    k = np.arange(1, n, dtype=np.float64)[None, :]
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        # 1 - exp(-g) M(k, n, g); for g < 0 Kummer's transformation keeps it accurate
        top = np.where(g > 0, 1 - np.exp(-np.abs(g)) * hyp1f1(k, n, np.abs(g)),
                       1 - hyp1f1(n - k, n, np.abs(g)))
        core = top / (1 - np.exp(-g))
    core = np.where(np.abs(g) < 1e-9, (n - k) / n, core)
    return n / (k * (n - k)) * core


def projection(n, k, m=PROJECT):
    """h[i, j-1] = chance of j = 1 .. m-1 derived letters among m genomes drawn
    without replacement from n genomes of which k are derived (0 where n < m)."""
    n, k = np.asarray(n, dtype=np.float64), np.asarray(k, dtype=np.float64)
    h = np.zeros((len(n), m - 1))
    logc = lambda a, b: gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1)   # noqa: E731
    for j in range(1, m):
        ok = (k >= j) & (n - k >= m - j) & (n >= m)
        with np.errstate(invalid="ignore"):
            h[:, j - 1] = np.nan_to_num(np.where(ok, np.exp(logc(k, j) + logc(n - k, m - j) - logc(n, m)), 0.0))
    return h


def project(n, k, m=PROJECT):
    """(w, s): w = chance that both letters are seen among m genomes,
    s = sum over j of chance x j / m."""
    h = projection(n, k, m)
    return h.sum(axis=1), h @ (np.arange(1, m) / m)


# ---------------------------------------------------------------- polarisation

def polarise(first, second, outs):
    """Ancestral letter at each SNP: the letter every outgroup in `outs`
    carries, if they all carry the same one and it is one of the SNP's two
    letters (`first`, `second`); 4 otherwise. outs: array [outgroup, snp]."""
    o = outs[0]
    agree = (outs == o[None, :]).all(axis=0) & (o < 4)
    return np.where(agree & ((o == first) | (o == second)), o, 4).astype(np.uint8)


def codon_partners(pos, tabs, genes):
    """The two other positions of each coding position's codon. [2, len(pos)]"""
    gi = tabs["gene"][pos]
    first = np.array([g[0] for g in genes], dtype=np.int64)[gi]
    last = np.array([g[1] for g in genes], dtype=np.int64)[gi]
    s = tabs["strand"][pos].astype(np.int64)
    cp = np.where(s > 0, (pos - first) % 3, (last - pos) % 3)
    others = np.stack([np.where(cp == 0, 1, 0), np.where(cp == 2, 1, 2)])
    return pos[None, :] + s[None, :] * (others - cp[None, :])


def same_codon(out, ref, pos, tabs, genes):
    """True where the outgroup is lined up at both other positions of the codon
    and carries the reference's letters there (so the site is silent in it too)."""
    p = codon_partners(pos, tabs, genes)
    return (out[p[0]] == ref[p[0]]) & (out[p[1]] == ref[p[1]])


# ---------------------------------------------------------------- tests A and C

def ratio_draws(num_a, den_a, num_b, den_b, blocks, n_blocks, weights, how):
    """Statistic and its bootstrap draws from per-row numerators and denominators.
    how = "difference": num_a/den_a - num_b/den_b; "log_ratio": ln((num_a/den_a)/(num_b/den_b))."""
    sums = np.stack([np.bincount(blocks, weights=v, minlength=n_blocks) for v in (num_a, den_a, num_b, den_b)])
    def stat(t):
        with np.errstate(divide="ignore", invalid="ignore"):
            a, b = t[0] / t[1], t[2] / t[3]
            return a - b if how == "difference" else np.log(a / b)
    return float(stat(sums.sum(axis=1))), stat((weights @ sums.T).T)


def frequency_difference(n, k, d, blocks, n_blocks, weights, m=PROJECT, top_half=True, raw=False):
    """Test A. Returns dict with value, draws, SNP counts and the two means."""
    use = (d != 0) & (n >= m)
    if raw:
        w, s = np.ones(len(n)), k / np.maximum(n, 1)
    else:
        w, s = project(n, k, m)
    if top_half and use.any():
        use &= np.abs(d) >= np.median(np.abs(d[use]))
    up, down = use & (d > 0), use & (d < 0)
    value, draws = ratio_draws(s * up, w * up, s * down, w * down, blocks, n_blocks, weights, "difference")
    return {"value": value, "draws": draws, "n_improving": int(up.sum()), "n_worsening": int(down.sum()),
            "mean_improving": float((s * up).sum() / max((w * up).sum(), 1e-300)),
            "mean_worsening": float((s * down).sum() / max((w * down).sum(), 1e-300))}


def mk_ratio(d_fixed, blocks_fixed, d_snp, blocks_snp, n_blocks, weights):
    """Test C. Returns ln of the ratio, its draws and the four counts."""
    fi, fw = (d_fixed > 0).astype(float), (d_fixed < 0).astype(float)
    pi, pw = (d_snp > 0).astype(float), (d_snp < 0).astype(float)
    sums = np.stack([np.bincount(b, weights=v, minlength=n_blocks)
                     for b, v in ((blocks_fixed, fi), (blocks_fixed, fw), (blocks_snp, pi), (blocks_snp, pw))])
    def stat(t):
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.log((t[0] / t[1]) / (t[2] / t[3]))
    return {"value": float(stat(sums.sum(axis=1))), "draws": stat((weights @ sums.T).T),
            "fixed_improving": int(fi.sum()), "fixed_worsening": int(fw.sum()),
            "snp_improving": int(pi.sum()), "snp_worsening": int(pw.sum())}


# ---------------------------------------------------------------- test B

def rho_of(d, bins=RHO_BINS):
    """For each SNP: (number of SNPs with the opposite sign of d) / (number with
    its own sign), within its bin of |d| (bins hold equal numbers of SNPs)."""
    a = np.abs(d)
    edges = np.quantile(a, np.linspace(0, 1, bins + 1)[1:-1]) if len(a) else []
    b = np.searchsorted(edges, a, side="right")
    pos = np.bincount(b, weights=(d > 0), minlength=bins) + 1.0
    neg = np.bincount(b, weights=(d <= 0), minlength=bins) + 1.0
    return np.where(d > 0, neg[b] / pos[b], pos[b] / neg[b])


def tilt_table(m=PROJECT):
    """ln tilt_j(gamma) on GRID: array [grid, m-1]."""
    return np.log(spectrum(m, GRID) * np.arange(1, m)[None, :])


class SelectionFit:
    """Maximum-likelihood fit of  gamma = slope x d  with a free base spectrum
    and a given share `eps` (number or one per SNP) of wrongly called SNPs."""

    def __init__(self, n, k, d, eps=0.0, m=PROJECT):
        self.m = m
        self.h = projection(n, k, m)
        self.d = np.asarray(d, dtype=np.float64)
        self.sd = float(self.d.std()) or 1.0
        self.z = self.d / self.sd                    # the optimiser works with slope x sd
        self.eps = np.broadcast_to(np.asarray(eps, dtype=np.float64), self.d.shape)
        self.rho = rho_of(self.d)
        self.logt = tilt_table(m)

    def logq(self, gamma, logr):
        """ln chance of j = 1 .. m-1, per SNP: cubic interpolation of the tilt in gamma."""
        u = (np.clip(gamma, GRID[1], GRID[-3]) - GRID[0]) / GAMMA_STEP
        i = np.floor(u).astype(np.int64)
        t = (u - i)[:, None]
        a = (-t * (t - 1) * (t - 2) / 6 * self.logt[i - 1] + (t + 1) * (t - 1) * (t - 2) / 2 * self.logt[i]
             - (t + 1) * t * (t - 2) / 2 * self.logt[i + 1] + (t + 1) * t * (t - 1) / 6 * self.logt[i + 2])
        a = a + logr[None, :]
        top = a.max(axis=1, keepdims=True)
        return a - top - np.log(np.exp(a - top).sum(axis=1, keepdims=True))

    def loglik_rows(self, theta):
        logr = np.concatenate(([0.0], theta[1:]))
        q = np.exp(self.logq(theta[0] * self.z, logr))
        if self.eps.any():
            wrong = np.exp(self.logq(-theta[0] * self.z, logr))[:, ::-1]
            er = (self.eps * self.rho)[:, None]
            q = ((1 - self.eps)[:, None] * q + er * wrong) / ((1 - self.eps)[:, None] + er)
        return (self.h * np.log(np.maximum(q, 1e-300))).sum(axis=1)

    def fit(self):
        base = self.h.sum(axis=0) + 1.0
        start = np.concatenate(([0.0], np.log(base[1:] / base[0])))
        r = minimize(lambda t: -self.loglik_rows(t).sum(), start, method="L-BFGS-B",
                     bounds=[(-10, 10)] + [(-12, 12)] * (self.m - 2))
        self.theta = r.x
        return self.theta

    def draws(self, blocks, n_blocks, weights):
        """Slope (per unit of d) of each bootstrap draw: one Newton step from
        the full-sample fit with the blocks re-weighted."""
        th, p, h = self.theta, len(self.theta), FD_STEP
        agg = lambda v: np.bincount(blocks, weights=v, minlength=n_blocks)   # noqa: E731

        def rows(*shift):
            t = th.copy()
            for j, v in shift:
                t[j] += v
            return self.loglik_rows(t)
        f0 = rows()
        plus = [rows((j, h)) for j in range(p)]
        minus = [rows((j, -h)) for j in range(p)]
        G = np.zeros((n_blocks, p))
        H = np.zeros((n_blocks, p, p))
        for a in range(p):
            G[:, a] = agg((plus[a] - minus[a]) / (2 * h))
            H[:, a, a] = agg((plus[a] - 2 * f0 + minus[a]) / h ** 2)
            for b in range(a + 1, p):
                mixed = (rows((a, h), (b, h)) - rows((a, h), (b, -h))
                         - rows((a, -h), (b, h)) + rows((a, -h), (b, -h))) / (4 * h * h)
                H[:, a, b] = H[:, b, a] = agg(mixed)
        g = weights @ G
        hh = -np.einsum("db,bkl->dkl", weights, H) + 1e-9 * np.eye(p)
        return (th[0] + np.linalg.solve(hh, g[:, :, None])[:, 0, 0]) / self.sd

    @property
    def slope(self):
        return float(self.theta[0] / self.sd)


def miscall_table(species_letter, outgroup_letter):
    """e[x, y] = among unvaried sites where the species carries x and the
    outgroups are lined up and agree, the share at which they show y."""
    m = np.zeros((4, 4))
    np.add.at(m, (species_letter, outgroup_letter), 1)
    return m / np.maximum(m.sum(axis=1, keepdims=True), 1)


def miscall_share(e, ancestral, derived):
    """eps per SNP called "ancestral y, derived x": the weight of "really x,
    outgroups changed to y" against "really y, outgroups unchanged"."""
    wrong, right = e[derived, ancestral], e[ancestral, ancestral]
    return wrong / np.maximum(wrong + right, 1e-300)
