"""Fits used to measure the "whole-turn preference" of Claude Conjecture #266.

The page defines the preference as "the log amplitude of the oscillation in
frequency across change sizes" relative to "a smooth background", and its excess
in divergent over convergent spacers by "a logistic regression [that] related
spacer type to length change (7-60 bp), with an 11.2 bp cosine and a quadratic
background in log length change". Two models implement that here:

  preference(counts)      Poisson regression for one spacer type
        log E[n(d)] = b0 + b1 L + ... + bq L^q + A cos(2 pi d / P),  L = ln d
  excess(counts1, counts0) logistic regression between two spacer types
        logit Pr(type 1 | d) = same right-hand side, coefficient E on the cosine

A is the preference and E the excess. A positive value means more changes at
d = P, 2P, ... than half-way between. exp(2A) is the ratio of whole-turn to
half-turn frequency, so A = 0.35 means about twice as many, as on the page.
The page states the quadratic background only for the logistic regression;
using the same form for the Poisson fit is this re-run's reading.

Open choices, all arguments: the size range, the period P, the background
degree q, free phase (adds a sine term), and two ways to handle sizes that are
multiples of 3 (codon-sized steps from shifted gene starts): an indicator
(mult3) or leaving those sizes out of the fit (drop3).

With free_phase the value returned is still the cosine coefficient, i.e. the
part of the wave that peaks at whole turns. It can be negative, so its
interval can include zero. (The full amplitude sqrt(sin^2 + cos^2) is never
negative and is therefore biased upward when there is no wave; `wave` returns
it together with the position of the first peak, for description only.)
"""
import numpy as np

PERIOD = 11.2
PERIOD_GRID = np.round(np.arange(9.0, 14.0001, 0.1), 1)


def design(d, period, degree=2, free_phase=False, mult3=False):
    """Design matrix; the cosine is always the LAST column (sine before it)."""
    d = np.asarray(d, dtype=float)
    L = np.log(d)
    L = L - L.mean()                       # centring only helps the numerics
    cols = [L ** j for j in range(degree + 1)]
    if mult3:
        cols.append((d % 3 == 0).astype(float))
    if free_phase:
        cols.append(np.sin(2 * np.pi * d / period))
    cols.append(np.cos(2 * np.pi * d / period))
    return np.column_stack(cols)


def _loglik(X, y, m, beta):
    eta = np.clip(X @ beta, -30, 30)
    if m is None:
        mu = np.exp(eta)
        return eta, mu, mu, float(np.sum(y * eta - mu))
    p = 1.0 / (1.0 + np.exp(-eta))
    return eta, m * p, m * p * (1 - p), float(np.sum(y * np.log(p) + (m - y) * np.log1p(-p)))


def glm(X, y, m=None, iters=100, tol=1e-10):
    """Maximum-likelihood fit by iteratively reweighted least squares.

    Poisson with log link when m is None, else binomial (y successes of m)
    with logit link. Returns (coefficients, log-likelihood without constants);
    the log-likelihood always belongs to the returned coefficients.
    """
    y = np.asarray(y, dtype=float)
    if m is None:
        beta = np.linalg.lstsq(X, np.log(y + 0.5), rcond=None)[0]
    else:
        m = np.asarray(m, dtype=float)
        beta = np.zeros(X.shape[1])
        p0 = min(max(y.sum() / max(m.sum(), 1.0), 1e-6), 1 - 1e-6)
        beta[0] = np.log(p0 / (1 - p0))
    eta, mu, w, ll = _loglik(X, y, m, beta)
    for _ in range(iters):
        w = np.maximum(w, 1e-12)
        z = eta + (y - mu) / w
        beta = np.linalg.solve(X.T @ (X * w[:, None]) + 1e-12 * np.eye(X.shape[1]),
                               X.T @ (w * z))
        last = ll
        eta, mu, w, ll = _loglik(X, y, m, beta)
        if abs(ll - last) < tol * (abs(ll) + 1):
            break
    return beta, ll


def _sizes(lo, hi, drop3):
    d = np.arange(lo, hi + 1)
    return d[d % 3 != 0] if drop3 else d


def _fit_one(counts, lo, hi, period, degree, free_phase, mult3, drop3):
    d = _sizes(lo, hi, drop3)
    return glm(design(d, period, degree, free_phase, mult3), np.asarray(counts, dtype=float)[d])


def _fit_two(counts1, counts0, lo, hi, period, degree, free_phase, mult3, drop3):
    d = _sizes(lo, hi, drop3)
    y = np.asarray(counts1, dtype=float)[d]
    m = y + np.asarray(counts0, dtype=float)[d]
    keep = m > 0
    return glm(design(d, period, degree, free_phase, mult3)[keep], y[keep], m[keep])


def preference(counts, lo=4, hi=70, period=PERIOD, degree=2, free_phase=False,
               mult3=False, drop3=False):
    """Whole-turn preference of one spacer type; counts[d] = changes of size d.
    Returns (cosine coefficient, log-likelihood)."""
    beta, ll = _fit_one(counts, lo, hi, period, degree, free_phase, mult3, drop3)
    return float(beta[-1]), ll


def excess(counts1, counts0, lo=7, hi=60, period=PERIOD, degree=2, free_phase=False,
           mult3=False, drop3=False):
    """Excess whole-turn preference of type 1 over type 0 (logistic regression).
    Returns (cosine coefficient, log-likelihood)."""
    beta, ll = _fit_two(counts1, counts0, lo, hi, period, degree, free_phase, mult3, drop3)
    return float(beta[-1]), ll


def wave(counts, counts0=None, period=PERIOD, **kw):
    """Free-phase description of the wave: (amplitude >= 0, first peak in bp).

    The peak position lies in [0, period); a value near 0 or near `period`
    means the peaks sit at whole turns. With counts0 the excess is described.
    """
    if counts0 is None:
        args = dict(lo=4, hi=70, degree=2, mult3=False, drop3=False)
        args.update(kw)
        beta, _ = _fit_one(counts, period=period, free_phase=True, **args)
    else:
        args = dict(lo=7, hi=60, degree=2, mult3=False, drop3=False)
        args.update(kw)
        beta, _ = _fit_two(counts, counts0, period=period, free_phase=True, **args)
    b_sin, b_cos = beta[-2], beta[-1]
    peak = (np.arctan2(b_sin, b_cos) * period / (2 * np.pi)) % period
    return float(np.hypot(b_sin, b_cos)), float(peak)


def best_period(fit, *args, any_sign=False, **kwargs):
    """Period in PERIOD_GRID (9.0-14.0 bp, step 0.1) with the highest likelihood.

    By default only periods whose fitted value is positive are eligible (a wave
    that peaks at whole turns). Returns (period, value), or (None, None) when no
    period is eligible. A result of 9.0 or 14.0 is the edge of the grid, not a
    located maximum.
    """
    best = (None, None, -np.inf)
    for p in PERIOD_GRID:
        a, ll = fit(*args, period=float(p), **kwargs)
        if (any_sign or a > 0) and ll > best[2]:
            best = (float(p), a, ll)
    return best[0], best[1]


def smooth_expected(counts, lo=4, hi=70, degree=5):
    """Expected counts from a smooth fit with NO wave (used to simulate a null)."""
    d = np.arange(lo, hi + 1)
    X = design(d, PERIOD, degree)[:, :-1]
    beta, _ = glm(X, np.asarray(counts, dtype=float)[lo:hi + 1])
    out = np.zeros(len(counts))
    out[lo:hi + 1] = np.exp(X @ beta)
    return out


def relative_frequency(counts, sizes, lo=4, hi=70, period=PERIOD, degree=2, with_cosine=True):
    """Observed / expected count pooled over `sizes`, where expected is the
    smooth background. with_cosine=True: background is the polynomial part of
    the fit that also contains the cosine. False: a fit with no cosine at all."""
    d = np.arange(lo, hi + 1)
    X = design(d, period, degree)
    if with_cosine:
        beta, _ = glm(X, counts[lo:hi + 1])
        bg = np.exp(X[:, :-1] @ beta[:-1])
    else:
        beta, _ = glm(X[:, :-1], counts[lo:hi + 1])
        bg = np.exp(X[:, :-1] @ beta)
    idx = [s - lo for s in sizes]
    return float(np.sum(np.asarray(counts)[list(sizes)]) / np.sum(bg[idx]))
