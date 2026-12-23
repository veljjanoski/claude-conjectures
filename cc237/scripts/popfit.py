"""Does the more common allele fit the periodic pattern? (page section 2)

The page: "A custom program scored fit from monomorphic flanking DNA, omitting
the nearest 6 bp on each side. Major-allele status was related to fit by
logistic regression at nonsingleton biallelic SNPs." It gives no formula for
"fit". This file is this re-run's own reading; every open choice is a named
constant or argument.

Terms
-----
SNP             a reference position where the lined-up genomes carry exactly
                two different letters (alleles).
major allele    the allele carried by more genomes.
monomorphic     a position where every lined-up genome has the same letter.
silent          a SNP inside a protein-coding gene whose two alleles encode the
                same amino acid. intergenic: outside every predicted gene.

The pattern
-----------
For every ordered pair of letters (a, y) and every distance d, count how often
a is followed by y exactly d positions later, using monomorphic positions only.
ln(observed / expected from the two letters' frequencies at that distance) is
the pair's log-ratio curve R_ay(d). Its periodic part is modelled as two
sinusoids of constant size, the two-turn wave (period P2) and the one-turn
wave (period P2/2), fitted by least squares over distances FIT_LO..FLANK after
the same codon smoothing and detrending as in the scan. P2 is the genome's
best two-turn period from the scan.

Raw score of a letter at a site
-------------------------------
The sum, over every monomorphic flanking position 7..FLANK bp away on either
side, of the fitted wave for (candidate letter, flanking letter, distance).
A high score means: the letters around this site, at the pattern's spacing,
are the ones that tend to accompany this letter.

Out-of-phase control
--------------------
The same sum with each wave moved along the sequence by a quarter of its own
period, as the page describes its control.

Calibration and slope
---------------------
The raw score adds up many flanking positions as if they were independent, so
its scale is arbitrary. It is calibrated on monomorphic sites of the same
kind: among sites that carry letter a or b, a logistic regression of "the
letter is a" on (score_a - score_b) gives a coefficient c. Fit = c x (raw
score difference). By construction, the letter present at monomorphic sites
follows fit with slope 1. The reported slope is the coefficient of fit in a
logistic regression of "a is the major allele" at SNPs. Slope 0: major
alleles do not follow the pattern at all. Slope 1 would need every major
allele to behave like an unvaried site; since the major allele is not always
the older one, the slope in this literal form tops out below 1 (about 0.3 to
0.65, depending on allele frequencies). fit_species.py therefore reports a
second, frequency-weighted form whose top is near 1, and the top itself.

Whether the page's "slope of 1" is on either of these scales cannot be told
from the page.
"""
import numpy as np

import periodicity as P

FLANK = 150           # farthest flanking position used (page: not stated)
NEAR = 6              # nearest positions left out on each side (page: 6)
FIT_LO = 25           # the wave is fitted on distances FIT_LO..FLANK
BLOCK = 50_000        # bootstrap block (page: 50 kb)
MIN_CALLED = 0.5      # a site is used when at least this share of genomes is lined up there
MIN_MINOR = 2         # "nonsingleton": the rarer allele is in at least 2 genomes
N_BOOT = 1000
SEED = 237
DEREP_IDENTITY = 0.9999   # variant "dereplicated": genomes more alike than this count once

_AA_TCAG = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_TCAG = {"T": 0, "C": 1, "A": 2, "G": 3}
AA = np.zeros(64, dtype="U1")           # index 16*b1 + 4*b2 + b3 with A,C,G,T = 0..3
for _i, _x in enumerate("ACGT"):
    for _j, _y in enumerate("ACGT"):
        for _k, _z in enumerate("ACGT"):
            AA[16 * _i + 4 * _j + _k] = _AA_TCAG[16 * _TCAG[_x] + 4 * _TCAG[_y] + _TCAG[_z]]
AA_CODE = np.unique(AA, return_inverse=True)[1]
STOP = np.unique(AA).tolist().index("*")


# ---------------------------------------------------------------- genes

def predict_genes(codes, starts):
    """Protein-coding genes of the reference with pyrodigal (as on the page).

    Returns a list of (first, last, strand) in joined coordinates, complete
    genes only (both ends inside the contig, length a multiple of 3).
    Also returns `covered`: how many predicted genes (complete or not) cover
    each position.
    """
    import pyrodigal
    letters = np.frombuffer(b"ACGTN", dtype=np.uint8)
    ends = list(starts[1:] - 1) + [len(codes) - 1]
    seqs = [letters[codes[s:e]].tobytes() for s, e in zip(starts, ends)]
    finder = pyrodigal.GeneFinder()
    finder.train(*[s for s in seqs if len(s) >= 20000] or seqs)
    genes = []
    covered = np.zeros(len(codes) + 1, dtype=np.int32)
    for s, seq in zip(starts, seqs):
        for g in finder.find_genes(seq):
            first, last = int(s) + g.begin - 1, int(s) + g.end - 1
            covered[first] += 1
            covered[last + 1] -= 1
            if not g.partial_begin and not g.partial_end and (last - first + 1) % 3 == 0:
                genes.append((first, last, int(g.strand)))
    return genes, np.cumsum(covered[:-1])


def codon_tables(codes, genes, covered):
    """Per position, from the reference sequence and the gene list.

    Returns a dict of arrays over reference positions:
      syn[b, p]   True when putting genome-strand letter b at p leaves the
                  amino acid unchanged (p inside exactly one complete gene,
                  not in its first or last codon, codon free of N and not a stop)
      strand[p]   +1 / -1 for such positions, 0 elsewhere
      gene[p]     index into `genes`, -1 elsewhere
      gc3         per gene: share of G or C at third codon positions
    """
    n = len(codes)
    syn = np.zeros((4, n), dtype=bool)
    strand = np.zeros(n, dtype=np.int8)
    gene = np.full(n, -1, dtype=np.int32)
    gc3 = np.zeros(len(genes))
    for gi, (first, last, s) in enumerate(genes):
        pos = np.arange(first, last + 1)
        seq = codes[pos]
        if s < 0:
            pos, seq = pos[::-1], np.where(seq[::-1] < 4, 3 - seq[::-1], 4)
        cod = seq.reshape(-1, 3).astype(np.int64)
        ok = (cod < 4).all(axis=1)
        idx = np.where(ok, 16 * cod[:, 0] + 4 * cod[:, 1] + cod[:, 2], 0)
        aa = AA_CODE[idx]
        ok &= aa != STOP
        ok[0] = ok[-1] = False
        third = cod[:, 2][(cod[:, 2] < 4)]
        gc3[gi] = np.isin(third, (1, 2)).mean() if len(third) else np.nan
        single = (covered[pos] == 1).reshape(-1, 3).all(axis=1)
        ok &= single
        weights = (16, 4, 1)
        for cp in range(3):
            p_cp = pos.reshape(-1, 3)[:, cp]
            for v in range(4):                       # v: letter in gene orientation
                alt = idx + (v - cod[:, cp]) * weights[cp]
                same = ok & (AA_CODE[np.where(ok, alt, 0)] == aa)
                syn[v if s > 0 else 3 - v, p_cp] = same
            strand[p_cp[ok]] = s
            gene[p_cp[ok]] = gi
    return {"syn": syn, "strand": strand, "gene": gene, "gc3": gc3}


# ---------------------------------------------------------------- sites

def site_counts(calls):
    """Allele counts per reference position: array [4, n] and number of genomes called."""
    cnt = np.stack([(calls == b).sum(axis=0, dtype=np.int32) for b in range(4)])
    return cnt, cnt.sum(axis=0)


def dereplicate(calls, max_identity=DEREP_IDENTITY, rng_sites=200_000, seed=SEED):
    """Rows to keep so that no two kept genomes are more alike than max_identity.

    Identity is measured at a random sample of positions called in both
    genomes. Greedy, in row order (the reference, row 0, is always kept).
    """
    rng = np.random.default_rng(seed)
    cols = rng.choice(calls.shape[1], size=min(rng_sites, calls.shape[1]), replace=False)
    sub = calls[:, np.sort(cols)]
    keep = [0]
    for i in range(1, len(sub)):
        dup = False
        for j in keep:
            both = (sub[i] < 4) & (sub[j] < 4)
            if both.sum() >= 1000 and (sub[i][both] == sub[j][both]).mean() > max_identity:
                dup = True
                break
        if not dup:
            keep.append(i)
    return np.array(keep)


# ---------------------------------------------------------------- pattern

def cross_counts(x, starts, maxlag):
    """counts[a, y, d] = number of positions i with letter a at i and y at i+d,
    both inside the same contig. x: bool [4, n] (masked indicators)."""
    n = x.shape[1]
    out = np.zeros((4, 4, maxlag + 1))
    bounds = list(starts) + [n]
    for s, e in zip(bounds[:-1], bounds[1:]):
        if e - s - 1 < 2 * maxlag:          # contig length without its separator
            continue
        m = P._fast_len(e - s + maxlag + 1)
        f = [np.fft.rfft(x[b, s:e].astype(np.float64), m) for b in range(4)]
        for a in range(4):
            for y in range(4):
                out[a, y] += np.rint(np.fft.irfft(np.conj(f[a]) * f[y], m)[: maxlag + 1])
    return out


def log_ratio(counts):
    """R[a, y, d] = ln(observed / expected) with the margins taken at each d."""
    tot = counts.sum(axis=(0, 1))
    row = counts.sum(axis=1)[:, None, :]
    col = counts.sum(axis=0)[None, :, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.log(counts * tot / (row * col))
    R[:, :, 0] = 0.0                 # distance 0 is never used (a letter with itself)
    if not np.isfinite(R).all():
        raise ValueError("a pair of letters never occurs at some distance: genome too small")
    return R


def fit_waves(R, p2, fit_lo=FIT_LO, flank=FLANK):
    """Least-squares size and phase of the two waves in every pair's curve.

    Returns g[component, a, y] complex, component 0 = two-turn (period p2),
    1 = one-turn (period p2 / 2), such that the wave is Re(g * exp(i w d)).
    """
    g = np.zeros((2, 4, 4), dtype=np.complex128)
    w = (2 * np.pi / p2, 4 * np.pi / p2)
    att = [(1 + 2 * np.cos(x)) / 3 for x in w]      # undo the 3-lag codon smoothing
    for a in range(4):
        for y in range(4):
            lags, x = P.prepare(R[a, y], (fit_lo, flank))
            design = np.column_stack([np.cos(w[0] * lags), np.sin(w[0] * lags),
                                      np.cos(w[1] * lags), np.sin(w[1] * lags)])
            coef = np.linalg.lstsq(design, x, rcond=None)[0]
            g[0, a, y] = (coef[0] - 1j * coef[1]) / att[0]
            g[1, a, y] = (coef[2] - 1j * coef[3]) / att[1]
    return g


def flank_sums(x, starts, omega, near=NEAR, flank=FLANK):
    """Complex flank sums for every position and letter.

    right[y, i] = sum over d = near+1..flank of x[y, i+d] * exp(i omega d)
    left[y, i]  = sum over d = near+1..flank of x[y, i-d] * exp(i omega d)
    Sums stop at contig ends.
    """
    n = x.shape[1]
    right = np.zeros((4, n), dtype=np.complex128)
    left = np.zeros((4, n), dtype=np.complex128)
    bounds = list(starts) + [n]
    for s, e in zip(bounds[:-1], bounds[1:]):
        m = e - s
        j = np.arange(m)
        ph = np.exp(1j * omega * j)
        for y in range(4):
            z = x[y, s:e] * ph
            c = np.concatenate(([0], np.cumsum(z)))
            hi = np.minimum(j + flank + 1, m)
            lo = np.minimum(j + near + 1, m)
            right[y, s:e] = (c[hi] - c[lo]) * np.conj(ph)
            cb = np.conj(c)
            hi = np.maximum(j - near, 0)
            lo = np.maximum(j - flank, 0)
            left[y, s:e] = (cb[hi] - cb[lo]) * ph
    return right, left


def raw_scores(x, starts, g, p2, near=NEAR, flank=FLANK):
    """Raw score of each letter at each position.

    Returns float32 array [kind, letter, position] with kind
      0 two-turn wave   1 one-turn wave   2 two-turn, out of phase   3 one-turn, out of phase
    "Out of phase" moves the wave along the sequence by a quarter of its period.
    """
    n = x.shape[1]
    out = np.zeros((4, 4, n), dtype=np.float32)
    for comp, omega in enumerate((2 * np.pi / p2, 4 * np.pi / p2)):
        right, left = flank_sums(x, starts, omega, near, flank)
        for a in range(4):
            # right flank: a at i, y at i+d -> curve (a, y); left flank: y at i-d, a at i -> (y, a)
            zr = (g[comp, a, :, None] * right).sum(axis=0)
            zl = (g[comp, :, a, None] * left).sum(axis=0)
            out[comp, a] = (zr + zl).real
            # shift by +P/4: wave(d - P/4) on the right, wave(d + P/4) on the left
            out[2 + comp, a] = (-1j * zr + 1j * zl).real
    return out


# ---------------------------------------------------------------- regression

def logistic(X, y, iters=50, ridge=1e-8):
    """Maximum-likelihood logistic regression by Newton's method. Returns beta."""
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        eta = np.clip(X @ beta, -30, 30)
        p = 1 / (1 + np.exp(-eta))
        grad = X.T @ (y - p)
        H = (X * (p * (1 - p))[:, None]).T @ X + ridge * np.eye(X.shape[1])
        step = np.linalg.solve(H, grad)
        beta += step
        if np.abs(step).max() < 1e-10:
            break
    return beta


def block_pieces(X, y, beta, blocks):
    """Per-block gradient and Hessian of the log-likelihood at beta."""
    eta = np.clip(X @ beta, -30, 30)
    p = 1 / (1 + np.exp(-eta))
    order = np.argsort(blocks, kind="stable")
    sb = blocks[order]
    ids, first = np.unique(sb, return_index=True)
    bounds = list(first) + [len(sb)]
    k = X.shape[1]
    G = np.zeros((len(ids), k))
    H = np.zeros((len(ids), k, k))
    r = y - p
    w = p * (1 - p)
    for i, (s, e) in enumerate(zip(bounds[:-1], bounds[1:])):
        rows = order[s:e]
        Xb = X[rows]
        G[i] = Xb.T @ r[rows]
        H[i] = (Xb * w[rows][:, None]).T @ Xb
    return ids, G, H


def one_step(beta, G, H, weights, col):
    """One Newton step from beta with blocks re-weighted; returns coefficient `col`."""
    g = (weights[:, None] * G).sum(axis=0)
    h = (weights[:, None, None] * H).sum(axis=0) + 1e-8 * np.eye(len(beta))
    return beta[col] + np.linalg.solve(h, g)[col]


class CellDesign:
    """A logistic-regression design whose rows fall into a few categorical cells.

    Row i has the design vector  [ C[cell_i] , z_1[i] * E_1[cell_i] , z_2[i] * E_2[cell_i] , ... ]
    where C and the E_v are small per-cell tables and the z_v are per-row numbers.
    This gives exactly the same fit as the dense matrix (see the unit test) but
    only needs sums per cell, which is far faster for a million rows.
    """

    def __init__(self, cell, C, zs, Es):
        self.cell = np.asarray(cell, dtype=np.int64)
        self.zs = [np.asarray(z, dtype=np.float64) for z in zs]
        self.ncell = C.shape[0]
        widths = [C.shape[1]] + [E.shape[1] for E in Es]
        self.k = int(sum(widths))
        nv = len(zs)
        self.A = np.zeros((self.ncell, 1 + nv, self.k))
        self.A[:, 0, : widths[0]] = C
        off = widths[0]
        for v, E in enumerate(Es):
            self.A[:, 1 + v, off: off + widths[1 + v]] = E
            off += widths[1 + v]

    def eta(self, beta):
        part = self.A @ beta                       # [cell, 1 + nv]
        out = part[self.cell, 0]
        for v, z in enumerate(self.zs):
            out = out + z * part[self.cell, 1 + v]
        return out

    def sums(self, r, w, group, ngroup):
        """Per group: first moments of r and second moments of w over (1, z_1, z_2, ...)."""
        f = [None] + self.zs
        nv1 = len(f)
        m = np.zeros((ngroup, nv1))
        M = np.zeros((ngroup, nv1, nv1))
        for a in range(nv1):
            ra = r if f[a] is None else r * f[a]
            m[:, a] = np.bincount(group, weights=ra, minlength=ngroup)
            for b in range(a, nv1):
                wab = w if f[a] is None else w * f[a]
                if f[b] is not None:
                    wab = wab * f[b]
                M[:, a, b] = M[:, b, a] = np.bincount(group, weights=wab, minlength=ngroup)
        return m, M

    def fit(self, y, iters=50, ridge=1e-8):
        beta = np.zeros(self.k)
        for _ in range(iters):
            p = 1 / (1 + np.exp(-np.clip(self.eta(beta), -30, 30)))
            m, M = self.sums(y - p, p * (1 - p), self.cell, self.ncell)
            grad = np.einsum("qik,qi->k", self.A, m)
            H = np.einsum("qik,qij,qjl->kl", self.A, M, self.A) + ridge * np.eye(self.k)
            step = np.linalg.solve(H, grad)
            beta += step
            if np.abs(step).max() < 1e-10:
                break
        return beta

    def block_pieces(self, y, beta, blocks, n_blocks):
        """Gradient [block, k] and Hessian [block, k, k] of the log-likelihood at beta."""
        p = 1 / (1 + np.exp(-np.clip(self.eta(beta), -30, 30)))
        group = blocks.astype(np.int64) * self.ncell + self.cell
        m, M = self.sums(y - p, p * (1 - p), group, n_blocks * self.ncell)
        m = m.reshape(n_blocks, self.ncell, -1)
        M = M.reshape(n_blocks, self.ncell, M.shape[1], M.shape[2])
        G = np.einsum("qik,bqi->bk", self.A, m)
        H = np.einsum("qik,bqij,qjl->bkl", self.A, M, self.A, optimize=True)
        return G, H


def one_step_all(beta, G, H, weights, col, ridge=1e-8):
    """One Newton step per bootstrap draw (rows of `weights` re-weight the blocks)."""
    g = weights @ G                                         # [draw, k]
    h = np.einsum("db,bkl->dkl", weights, H) + ridge * np.eye(len(beta))
    return beta[col] + np.linalg.solve(h, g[:, :, None])[:, col, 0]


def random_effects(est, se):
    """DerSimonian-Laird pooled estimate, its standard error, and tau^2."""
    est, se = np.asarray(est, float), np.asarray(se, float)
    w = 1 / se ** 2
    fixed = (w * est).sum() / w.sum()
    q = (w * (est - fixed) ** 2).sum()
    k = len(est)
    denom = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (q - (k - 1)) / denom) if k > 1 and denom > 0 else 0.0
    w2 = 1 / (se ** 2 + tau2)
    return float((w2 * est).sum() / w2.sum()), float(w2.sum() ** -0.5), float(tau2)
