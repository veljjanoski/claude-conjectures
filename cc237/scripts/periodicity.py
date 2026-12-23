"""Core measurements for the re-run of Claude Conjecture #237.

The page says only that "a custom program measured periodicity in base
composition, odd harmonics and phase coherence by distance". Every definition
below is therefore this re-run's own reading. Each choice that the page leaves
open is a named constant or a named argument, so that variants can be run.

Definitions
-----------
identity autocorrelation  I(d)
    The chance that two bases d positions apart on the same strand are the
    same letter, minus the chance expected from the genome's base composition.
    Counted over every contig of at least MIN_CONTIG bp; positions that are
    not A/C/G/T are left out of both numerator and denominator.
    Variants: the same quantity for one letter, or for the classes
    W = {A,T}, R = {A,G}, K = {G,T}.

lag window
    A range of distances d. The page names two: 60-250 bp and 300-1,100 bp.

periodic amplitude  A(P; window)
    The size of the sinusoid of period P in I(d) over a lag window, after
    (1) averaging each three neighbouring lags, which removes the 3-bp codon
        rhythm exactly, and
    (2) subtracting a running mean of DETREND lags, which removes the slow
        trend (DETREND = 43 leaves periods 21.5, 10.75, 7.17 bp untouched),
    using a Hann taper. See `amplitude_spectrum`.

z score of a peak
    (peak amplitude - mean) / standard deviation, where mean and standard
    deviation are taken over the amplitudes at the "background" Fourier
    frequencies of the same window: periods BG_PERIODS, leaving out a guard
    band around the peak's own period and its harmonics.
"""
import gzip

import numpy as np

MIN_CONTIG = 5000          # contigs shorter than this are ignored
MAXLAG = 1300              # largest distance kept (page's long window ends at 1,100)
SHORT_WINDOW = (60, 250)   # from the page
LONG_WINDOW = (300, 1100)  # from the page
DETREND = 43               # running-mean length used to remove the slow trend
TWO_TURN_BAND = (20.5, 22.5)   # "21-22 bp" read as what rounds to 21 or 22
ONE_TURN_BAND = (10.25, 11.25)  # half of the two-turn band
BG_PERIODS = (5.0, 40.0)   # periods whose amplitudes serve as background
GUARD_BINS = 3             # Fourier bins left out on each side of a harmonic
HALF_BLOCK = 50_000        # piece length for the two-halves check

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i
    _CODE[ord(_c.lower())] = _i

CLASSES = {
    "A": (0,), "C": (1,), "G": (2,), "T": (3,),
    "W": (0, 3), "R": (0, 2), "K": (2, 3),
}


def read_fasta(path):
    """Return a list of (name, codes) with codes 0-3 for ACGT and 4 otherwise."""
    opener = gzip.open if str(path).endswith(".gz") else open
    out, name, chunks = [], None, []
    with opener(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    out.append((name, _CODE[np.frombuffer(b"".join(chunks), dtype=np.uint8)]))
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line.strip())
    if name is not None:
        out.append((name, _CODE[np.frombuffer(b"".join(chunks), dtype=np.uint8)]))
    return out


def _fast_len(n):
    """Smallest 2^a 3^b 5^c >= n (fast FFT size)."""
    n = int(n)
    best = 1 << (n - 1).bit_length()
    p5 = 1
    while p5 < best:
        p35 = p5
        while p35 < best:
            x = p35
            while x < n:
                x *= 2
            best = min(best, x)
            p35 *= 3
        p5 *= 5
    return best


def pair_counts(contigs, maxlag=MAXLAG, classes=("A", "C", "G", "T"), min_contig=MIN_CONTIG):
    """Count position pairs (i, i+d), d = 0..maxlag, on the given strand.

    Returns (same, valid, tot):
      same[c][d]  pairs where both positions are in class c
      valid[d]    pairs where both positions are A/C/G/T
      tot[c]      positions in class c (over the contigs used)
    Exact integer counts, obtained by FFT and rounding.
    """
    same = {c: np.zeros(maxlag + 1) for c in classes}
    valid = np.zeros(maxlag + 1)
    tot = {c: 0 for c in classes}
    for _, codes in contigs:
        n = len(codes)
        if n < min_contig:
            continue
        m = _fast_len(n + maxlag + 1)
        ok = (codes < 4).astype(np.float64)
        f = np.fft.rfft(ok, m)
        valid += np.rint(np.fft.irfft(f * np.conj(f), m)[: maxlag + 1])
        for c in classes:
            x = np.isin(codes, CLASSES[c]).astype(np.float64)
            tot[c] += int(x.sum())
            f = np.fft.rfft(x, m)
            same[c] += np.rint(np.fft.irfft(f * np.conj(f), m)[: maxlag + 1])
    return same, valid, tot


def autocorrelation(same, valid, tot, classes=("A", "C", "G", "T")):
    """I(d) for d = 0..maxlag: sum over classes of P(both in class) - p_class^2."""
    n = valid[0]
    out = np.zeros(len(valid))
    with np.errstate(invalid="ignore", divide="ignore"):
        for c in classes:
            out += same[c] / valid - (tot[c] / n) ** 2
    return out


def prepare(ac, window, detrend=DETREND, codon_smooth=True):
    """Lags and the smoothed, detrended autocorrelation inside a lag window."""
    lo, hi = window
    x = np.asarray(ac, dtype=np.float64)
    if codon_smooth:
        y = x.copy()
        y[1:-1] = (x[:-2] + x[1:-1] + x[2:]) / 3.0
        x = y
    if detrend:
        half = detrend // 2
        if lo - half < 1 or hi + half >= len(x):
            raise ValueError("lag window too close to the ends for this detrend length")
        c = np.concatenate(([0.0], np.cumsum(x)))
        d = np.arange(lo, hi + 1)
        x_d = x[lo: hi + 1] - (c[d + half + 1] - c[d - half]) / detrend
    else:
        x_d = x[lo: hi + 1] - x[lo: hi + 1].mean()
    return np.arange(lo, hi + 1), x_d


def amplitude_at(lags, x, periods):
    """Amplitude and phase of the sinusoid of each period in x(lags), Hann taper.

    A pure cosine of amplitude a gives a at its own period. Phase is that of
    a*cos(2*pi*d/P + phase) with d the lag itself.
    """
    n = len(lags)
    w = np.hanning(n + 2)[1:-1]
    periods = np.atleast_1d(np.asarray(periods, dtype=np.float64))
    e = np.exp(-2j * np.pi * np.outer(1.0 / periods, lags))
    z = (e * (w * x)).sum(axis=1) * 2.0 / w.sum()
    return np.abs(z), np.angle(z)


def background_periods(window, peak_period, bg=BG_PERIODS, guard=GUARD_BINS, harmonics=6):
    """Periods of the window's Fourier frequencies that count as background."""
    n = window[1] - window[0] + 1
    k = np.arange(1, n // 2)
    f = k / n
    keep = (f >= 1.0 / bg[1]) & (f <= 1.0 / bg[0])
    for h in range(1, harmonics + 1):
        keep &= np.abs(f - h / peak_period) > guard / n
    return 1.0 / f[keep]


def peak_in_band(ac, window, band, step=0.01, detrend=DETREND, codon_smooth=True,
                 guard_period=None):
    """Best period in `band`, its amplitude, phase and z score in a lag window.

    guard_period: the period whose harmonics are left out of the background
    (default: the peak itself). For a one-turn peak pass the two-turn period,
    so that the same background serves both.
    """
    lags, x = prepare(ac, window, detrend, codon_smooth)
    grid = np.arange(band[0], band[1] + step / 2, step)
    amp, ph = amplitude_at(lags, x, grid)
    i = int(np.argmax(amp))
    period = float(grid[i])
    bgp = background_periods(window, guard_period or period)
    bg, _ = amplitude_at(lags, x, bgp)
    z = (amp[i] - bg.mean()) / bg.std(ddof=1)
    return {"period": period, "amp": float(amp[i]), "phase": float(ph[i]), "z": float(z),
            "bg_mean": float(bg.mean()), "bg_sd": float(bg.std(ddof=1))}


def z_at(ac, window, period, guard_period, detrend=DETREND, codon_smooth=True):
    """Amplitude and z score at one given period (no search)."""
    lags, x = prepare(ac, window, detrend, codon_smooth)
    amp, _ = amplitude_at(lags, x, [period])
    bg, _ = amplitude_at(lags, x, background_periods(window, guard_period))
    return float(amp[0]), float((amp[0] - bg.mean()) / bg.std(ddof=1))


def measure(ac, short=SHORT_WINDOW, long_=LONG_WINDOW, detrend=DETREND,
            two_band=TWO_TURN_BAND, codon_smooth=True):
    """All per-genome statistics from one autocorrelation curve.

    The two-turn period P2 is searched in the long window. Everything else is
    read at P2 and its harmonics, so that "two-turn" always means one period
    and "one-turn" is exactly half of it.

    Returns a dict:
      p2          best two-turn period (bp) in the long window
      z2_long     z of the amplitude at P2, long window (1st, an odd harmonic)
      z1_long     z of the amplitude at P2/2, long window (2nd harmonic = one turn)
      z3_long     z of the amplitude at P2/3, long window (3rd, an odd harmonic)
      a2_long, a2_short, a1_long, a1_short   amplitudes
      ratio2      a2_long / a2_short   (how much of the two-turn wave survives)
      ratio1      a1_long / a1_short
      p1_free     best one-turn period searched freely in 9.5-12.0 bp, long window
      z1_free     its z score
    """
    r = {}
    pk = peak_in_band(ac, long_, two_band, detrend=detrend, codon_smooth=codon_smooth)
    p2 = pk["period"]
    r["p2"], r["z2_long"], r["a2_long"] = p2, pk["z"], pk["amp"]
    r["a1_long"], r["z1_long"] = z_at(ac, long_, p2 / 2, p2, detrend, codon_smooth)
    _, r["z3_long"] = z_at(ac, long_, p2 / 3, p2, detrend, codon_smooth)
    r["a2_short"], r["z2_short"] = z_at(ac, short, p2, p2, detrend, codon_smooth)
    r["a1_short"], r["z1_short"] = z_at(ac, short, p2 / 2, p2, detrend, codon_smooth)
    r["ratio2"] = r["a2_long"] / r["a2_short"] if r["a2_short"] > 0 else float("nan")
    r["ratio1"] = r["a1_long"] / r["a1_short"] if r["a1_short"] > 0 else float("nan")
    free = peak_in_band(ac, long_, (9.5, 12.0), detrend=detrend, codon_smooth=codon_smooth)
    r["p1_free"] = free["period"]
    # background as for a two-turn pattern of twice this period, so that a
    # two-turn peak, if any, does not count as background
    _, r["z1_free"] = z_at(ac, long_, free["period"], 2 * free["period"], detrend, codon_smooth)
    return r


def genome_autocorrelations(path, maxlag=MAXLAG, min_contig=MIN_CONTIG):
    """Autocorrelation curves of one genome file.

    Returns (curves, info): curves maps a name to I(d), d = 0..maxlag:
      "identity"  the four letters summed (the main reading)
      "A","C","G","T"  one letter each
      "W","R","K"      two-letter classes
      "identity_half_a", "identity_half_b"   identity on two disjoint halves
    info has the number of contigs used and of valid positions.
    """
    return contig_curves(read_fasta(path), maxlag, min_contig)


def contig_curves(contigs, maxlag=MAXLAG, min_contig=MIN_CONTIG):
    """As genome_autocorrelations, from contigs already in memory."""
    names = ("A", "C", "G", "T", "W", "R", "K")
    same, valid, tot = pair_counts(contigs, maxlag, names, min_contig)
    curves = {"identity": autocorrelation(same, valid, tot, ("A", "C", "G", "T"))}
    for c in names:
        curves[c] = autocorrelation(same, valid, tot, (c,))
    # the same identity curve on two disjoint halves of the genome: the used
    # contigs are cut into HALF_BLOCK-bp pieces that go alternately to half a
    # and half b. A pattern that sits in one place (a single repeat array)
    # shows in one half only.
    halves = ([], [])
    k = 0
    for name, codes in contigs:
        if len(codes) < min_contig:
            continue
        for start in range(0, len(codes), HALF_BLOCK):
            halves[k % 2].append((name, codes[start: start + HALF_BLOCK]))
            k += 1
    for label, part in zip(("identity_half_a", "identity_half_b"), halves):
        if part:
            sm, vl, tt = pair_counts(part, maxlag, ("A", "C", "G", "T"), 0)
            curves[label] = autocorrelation(sm, vl, tt, ("A", "C", "G", "T"))
        else:
            curves[label] = np.full(maxlag + 1, np.nan)
    used = [len(s) for _, s in contigs if len(s) >= min_contig]
    info = {"contigs_used": len(used), "bp_used": int(sum(used)), "valid_bp": int(valid[0]),
            "gc": (tot["C"] + tot["G"]) / valid[0] if valid[0] else float("nan")}
    return curves, info
