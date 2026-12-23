"""Synthetic sequences for tests and for the no-signal simulation.

`planted` draws a random sequence in which the chance of each letter swings
with a chosen period. The phase of the swing drifts as a random walk, so the
pattern stays in step over a chosen distance only (the "coherence length").
With amp1 = amp2 = 0 the sequence has no periodicity at all.
"""
import numpy as np


def planted(n, rng, period2=21.5, amp2=0.0, amp1=0.0, coherence=1000.0,
            base=(0.3, 0.2, 0.2, 0.3), codon_amp=0.0):
    """Random sequence (codes 0-3 = ACGT) of length n.

    period2   the two-turn period in bp
    amp2      size of the two-turn swing in the chance of A (T swings opposite)
    amp1      size of the one-turn swing (period2 / 2), same letters
    coherence distance in bp over which the phase drifts by about one radian
    codon_amp size of a 3-bp swing in the chance of G (C opposite): a stand-in
              for the codon rhythm of real genes
    """
    step = (1.0 / coherence) ** 0.5 if coherence else 0.0
    drift = np.cumsum(rng.normal(0.0, step, n)) if step else np.zeros(n)
    i = np.arange(n)
    ph = 2 * np.pi * i / period2 + drift
    p = np.tile(np.asarray(base, dtype=np.float64), (n, 1))
    swing = amp2 * np.cos(ph) + amp1 * np.cos(2 * ph)
    p[:, 0] += swing
    p[:, 3] -= swing
    cod = codon_amp * np.cos(2 * np.pi * i / 3.0)
    p[:, 2] += cod
    p[:, 1] -= cod
    if p.min() <= 0:
        raise ValueError("amplitudes too large for the base composition")
    cum = np.cumsum(p, axis=1)
    u = rng.random(n)
    return (u[:, None] > cum[:, :3]).sum(axis=1).astype(np.uint8)


def iid_like(codes_list, rng):
    """One no-signal sequence per contig: same lengths, same overall composition."""
    allc = np.concatenate([c[c < 4] for c in codes_list])
    freq = np.bincount(allc, minlength=4) / len(allc)
    return [rng.choice(4, size=len(c), p=freq).astype(np.uint8) for c in codes_list]
