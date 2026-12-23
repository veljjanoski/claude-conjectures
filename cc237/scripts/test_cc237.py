"""Unit tests on hand-made inputs. Run:  python -I scripts/test_cc237.py"""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import align  # noqa: E402
import decay_sim  # noqa: E402
import fit_species  # noqa: E402
import outgroup as O  # noqa: E402
import outgroup_sim  # noqa: E402
import periodicity as P  # noqa: E402
import popfit as F  # noqa: E402
import synth  # noqa: E402


def brute_pairs(codes, maxlag, members):
    x = np.isin(codes, members)
    ok = codes < 4
    same = [int((x[: len(x) - d] & x[d:]).sum()) for d in range(maxlag + 1)]
    valid = [int((ok[: len(ok) - d] & ok[d:]).sum()) for d in range(maxlag + 1)]
    return np.array(same), np.array(valid)


class PairCounts(unittest.TestCase):
    def test_matches_brute_force(self):
        rng = np.random.default_rng(1)
        a = rng.integers(0, 5, 700).astype(np.uint8)     # includes code 4 (N)
        b = rng.integers(0, 4, 333).astype(np.uint8)
        contigs = [("a", a), ("b", b), ("tiny", rng.integers(0, 4, 20).astype(np.uint8))]
        same, valid, tot = P.pair_counts(contigs, maxlag=50, classes=("A", "W"), min_contig=100)
        for cls in ("A", "W"):
            want = sum(brute_pairs(c, 50, P.CLASSES[cls])[0] for c in (a, b))
            np.testing.assert_array_equal(same[cls], want)
        want_valid = sum(brute_pairs(c, 50, (0,))[1] for c in (a, b))
        np.testing.assert_array_equal(valid, want_valid)
        self.assertEqual(tot["A"], int((a == 0).sum() + (b == 0).sum()))

    def test_hand_example(self):
        # ACGTACGT: A at 0 and 4, so one A-A pair at distance 4 and none at 1-3
        codes = P._CODE[np.frombuffer(b"ACGTACGT", dtype=np.uint8)]
        same, valid, tot = P.pair_counts([("x", codes)], maxlag=5, classes=("A",), min_contig=1)
        np.testing.assert_array_equal(same["A"], [2, 0, 0, 0, 1, 0])
        np.testing.assert_array_equal(valid, [8, 7, 6, 5, 4, 3])

    def test_fasta_reader(self):
        import gzip
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "t.fna.gz"
            with gzip.open(f, "wb") as fh:
                fh.write(b">c1 first\nACGT\nacgn\n>c2\nTTTT\n")
            got = P.read_fasta(f)
        self.assertEqual([n for n, _ in got], ["c1", "c2"])
        np.testing.assert_array_equal(got[0][1], [0, 1, 2, 3, 0, 1, 2, 4])
        np.testing.assert_array_equal(got[1][1], [3, 3, 3, 3])


class Spectrum(unittest.TestCase):
    def test_cosine_amplitude_and_phase(self):
        d = np.arange(300, 1101)
        x = 0.7 * np.cos(2 * np.pi * d / 21.5 + 0.4)
        amp, ph = P.amplitude_at(d, x, [21.5, 13.0])
        self.assertAlmostEqual(amp[0], 0.7, places=3)
        self.assertAlmostEqual(ph[0], 0.4, places=3)
        self.assertLess(amp[1], 0.01)

    def test_detrend_keeps_wave_and_drops_codon_rhythm(self):
        d = np.arange(0, 1301)
        wave = 0.5 * np.cos(2 * np.pi * d / 21.5)
        codon = 3.0 * np.cos(2 * np.pi * d / 3.0)
        trend = 40.0 * np.exp(-d / 300.0)
        lags, x = P.prepare(wave + codon + trend, (300, 1100))
        amp, _ = P.amplitude_at(lags, x, [21.5, 3.0])
        # averaging three lags scales a 21.5-bp wave by (1 + 2 cos(2 pi / 21.5)) / 3
        self.assertAlmostEqual(amp[0], 0.5 * (1 + 2 * np.cos(2 * np.pi / 21.5)) / 3, places=2)
        self.assertLess(amp[1], 1e-6)

    def test_background_leaves_out_harmonics(self):
        bg = P.background_periods((300, 1100), 21.5)
        for h in (1, 2, 3, 4):
            self.assertTrue(np.all(np.abs(1 / bg - h / 21.5) > 3 / 801))
        self.assertTrue(bg.min() >= 5.0 and bg.max() <= 40.0)


class Planted(unittest.TestCase):
    """Whole-pipeline checks on synthetic sequences."""

    @staticmethod
    def run_seq(codes):
        same, valid, tot = P.pair_counts([("s", codes)], classes=("A", "C", "G", "T"))
        return P.measure(P.autocorrelation(same, valid, tot))

    def test_no_signal(self):
        zs = []
        for seed in range(6):
            rng = np.random.default_rng(seed)
            m = self.run_seq(synth.planted(400_000, rng, codon_amp=0.05))
            zs.append(m["z2_long"])
            self.assertLess(m["z1_long"], 6)
        self.assertLess(max(zs), 6)      # the search picks the best period, so z is not centred on 0

    def test_planted_two_turn(self):
        rng = np.random.default_rng(7)
        m = self.run_seq(synth.planted(1_000_000, rng, period2=21.6, amp2=0.05, amp1=0.05,
                                       coherence=1500, codon_amp=0.05))
        self.assertAlmostEqual(m["p2"], 21.6, delta=0.15)
        self.assertGreater(m["z2_long"], 8)
        self.assertGreater(m["z1_long"], 8)

    def test_planted_one_turn_only(self):
        rng = np.random.default_rng(8)
        m = self.run_seq(synth.planted(1_000_000, rng, period2=21.6, amp2=0.0, amp1=0.06,
                                       coherence=1500, codon_amp=0.05))
        self.assertLess(m["z2_long"], 6)             # no two-turn component
        self.assertAlmostEqual(m["p1_free"], 10.8, delta=0.1)
        self.assertGreater(m["z1_free"], 8)

    def test_short_coherence_fades_at_long_distance(self):
        rng = np.random.default_rng(9)
        m = self.run_seq(synth.planted(1_000_000, rng, period2=21.6, amp2=0.08, amp1=0.0,
                                       coherence=60, codon_amp=0.05))
        self.assertGreater(m["z2_short"], 8)         # visible at 60-250 bp
        self.assertLess(m["ratio2"], 0.25)           # mostly gone at 300-1,100 bp


def encode(text):
    return P._CODE[np.frombuffer(text.encode(), dtype=np.uint8)]


class Aligner(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(3)
        self.ref = rng.integers(0, 4, 60000).astype(np.uint8)
        self.rng = rng

    def test_snps_indels_and_reverse_strand(self):
        ref, rng = self.ref, self.rng
        q = ref.copy()
        snp = rng.choice(60000, 600, replace=False)
        q[snp] = (q[snp] + rng.integers(1, 4, 600)) % 4
        # 7 bp deleted at 20,000; 5 bp inserted at 40,000; second contig reverse-complemented
        q2 = np.concatenate([q[:20000], q[20007:40000], rng.integers(0, 4, 5).astype(np.uint8), q[40000:]])
        c1, c2 = q2[:30000], (3 - q2[30000:])[::-1].copy()
        out = align.call_bases(align.Reference([("r", ref)]), [("a", c1), ("b", c2)])[:60000]
        called = out < 4
        self.assertGreater(called.mean(), 0.99)
        self.assertEqual(int(((out != q) & called).sum()), 0)          # never a wrong letter
        self.assertFalse(called[20000:20007].any())                    # deleted DNA is not called
        found = (out != ref) & called
        self.assertEqual(int(found.sum()), int(called[snp].sum()))
        self.assertGreater(int(found.sum()), 580)

    def test_repeat_is_not_called(self):
        ref = self.ref.copy()
        ref[30000:30500] = ref[10000:10500]            # a 500-bp repeat in the reference
        out = align.call_bases(align.Reference([("r", ref)]), [("q", ref.copy())])[:60000]
        self.assertTrue((out[:9000] == ref[:9000]).all())
        self.assertTrue((out[10050:10450] == 4).all())  # no unique anchor inside the repeat
        self.assertTrue((out[30050:30450] == 4).all())

    def test_unrelated_stretch_of_equal_length_is_dropped(self):
        q = self.ref.copy()
        q[5000:5100] = self.rng.integers(0, 4, 100)     # 100 bp replaced by unrelated DNA
        out = align.call_bases(align.Reference([("r", self.ref)]), [("q", q)])[:60000]
        self.assertTrue((out[5010:5090] == 4).all())
        self.assertTrue((out[4000:4900] == self.ref[4000:4900]).all())


class Genes(unittest.TestCase):
    def test_synonymous_table(self):
        # forward gene ATG GCT CTA AAA TGG TAA at positions 10..27
        gene = "ATGGCTCTAAAATGGTAA"
        codes = encode("C" * 10 + gene + "C" * 12)
        covered = np.zeros(len(codes), dtype=np.int32)
        covered[10:28] = 1
        t = F.codon_tables(codes, [(10, 27, 1)], covered)
        self.assertEqual(t["syn"][:, 15].tolist(), [True, True, True, True])    # GCT third: fourfold
        self.assertEqual(t["syn"][:, 16].tolist(), [False, True, False, True])  # CTA first: C, T (Leu)
        self.assertEqual(t["syn"][:, 21].tolist(), [True, False, True, False])  # AAA third: A, G (Lys)
        self.assertEqual(t["syn"][:, 24].tolist(), [False, False, True, False])  # TGG third: only G
        self.assertFalse(t["syn"][:, 10:13].any())                               # start codon left out
        self.assertFalse(t["syn"][:, 25:28].any())                               # stop codon left out
        self.assertEqual(int(t["strand"][15]), 1)
        self.assertAlmostEqual(float(t["gc3"][0]), 2 / 6)                        # thirds G T A A G A

    def test_reverse_strand_gene(self):
        gene = "ATGGCTCTAAAATGGTAA"
        rc = "".join({"A": "T", "C": "G", "G": "C", "T": "A"}[c] for c in reversed(gene))
        codes = encode("C" * 10 + rc + "C" * 12)
        covered = np.zeros(len(codes), dtype=np.int32)
        covered[10:28] = 1
        t = F.codon_tables(codes, [(10, 27, -1)], covered)
        # gene position j sits at genome position 27 - j; GCT third (j = 5) -> 22, fourfold
        self.assertEqual(t["syn"][:, 22].tolist(), [True, True, True, True])
        # AAA third (j = 11) -> 16: gene letters A, G are genome letters T, C
        self.assertEqual(t["syn"][:, 16].tolist(), [False, True, False, True])
        self.assertEqual(int(t["strand"][22]), -1)


class Regression(unittest.TestCase):
    def test_logistic_and_one_step_bootstrap(self):
        rng = np.random.default_rng(5)
        n = 20000
        x = rng.normal(0, 1, n)
        X = np.column_stack([np.ones(n), x])
        y = (rng.random(n) < 1 / (1 + np.exp(-(0.3 + 0.8 * x)))).astype(float)
        beta = F.logistic(X, y)
        self.assertAlmostEqual(beta[1], 0.8, delta=0.06)
        blocks = np.arange(n) // 200
        ids, G, H = F.block_pieces(X, y, beta, blocks)
        np.testing.assert_allclose(G.sum(axis=0), 0, atol=1e-6)        # gradient is zero at the optimum
        full, quick = [], []
        for _ in range(60):
            w = rng.multinomial(len(ids), np.full(len(ids), 1 / len(ids))).astype(float)
            rows = np.repeat(np.arange(n), w[blocks].astype(int))
            full.append(F.logistic(X[rows], y[rows])[1])
            quick.append(F.one_step(beta, G, H, w, 1))
        np.testing.assert_allclose(quick, full, atol=0.004)            # one step ~ full refit

    def test_cell_design_equals_dense(self):
        rng = np.random.default_rng(6)
        n = 30000
        cell = rng.integers(0, 12, n)
        typ = cell // 4                                  # 3 types, 4 sub-cells each
        z, x = rng.normal(0, 1, n), rng.normal(0, 1, n)
        C = np.zeros((12, 3 + 9))
        T = np.zeros((12, 3))
        for q in range(12):
            C[q, q // 4] = 1
            T[q, q // 4] = 1
            if q % 4:
                C[q, 3 + (q // 4) * 3 + q % 4 - 1] = 1
        dense = np.column_stack([C[cell], z[:, None] * T[cell], x])
        truth = rng.normal(0, 0.5, dense.shape[1])
        y = (rng.random(n) < 1 / (1 + np.exp(-(dense @ truth)))).astype(float)
        d = F.CellDesign(cell, C, [z, x], [T, np.ones((12, 1))])
        beta = d.fit(y)
        np.testing.assert_allclose(beta, F.logistic(dense, y), atol=1e-6)
        blocks = np.arange(n) // 1000
        ids, G, H = F.block_pieces(dense, y, beta, blocks)
        G2, H2 = d.block_pieces(y, beta, blocks, 30)
        np.testing.assert_allclose(G2, G, atol=1e-8)
        np.testing.assert_allclose(H2, H, atol=1e-8)
        w = rng.multinomial(30, np.full(30, 1 / 30), size=5).astype(float)
        quick = F.one_step_all(beta, G2, H2, w, d.k - 1)
        slow = [F.one_step(beta, G, H, wi, d.k - 1) for wi in w]
        np.testing.assert_allclose(quick, slow, atol=1e-9)

    def test_random_effects(self):
        est, se, tau2 = F.random_effects([1.0, 1.0, 1.0], [0.1, 0.1, 0.1])
        self.assertAlmostEqual(est, 1.0)
        self.assertAlmostEqual(se, 0.1 / 3 ** 0.5)
        self.assertEqual(tau2, 0.0)
        est, se, tau2 = F.random_effects([0.0, 2.0], [0.1, 0.1])
        self.assertAlmostEqual(est, 1.0)
        self.assertGreater(tau2, 1.0)


class PlantedPopulation(unittest.TestCase):
    """A made-up species with a planted pattern and SNPs whose answer is known."""

    N_GENOMES = 12

    def population(self, mode, p2=21.6):
        rng = np.random.default_rng(11)
        n = 1_200_000
        g = self.N_GENOMES
        ref = synth.planted(n, rng, period2=21.6, amp2=0.10, amp1=0.10, coherence=3000)
        calls = np.tile(ref, (g, 1))
        sites = rng.choice(np.arange(1000, n - 1000), 90000, replace=False)
        other = (ref[sites] + rng.integers(1, 4, len(sites))) % 4
        if mode == "always_major":       # the genome's own letter is always the major allele
            carriers = rng.integers(2, 5, len(sites))
        elif mode == "coin":             # major allele chosen by coin toss
            carriers = np.where(rng.random(len(sites)) < 0.5, rng.integers(2, 5, len(sites)),
                                rng.integers(8, 11, len(sites)))
        else:                            # "neutral": the genome's letter is the older allele and the
            w = 1.0 / np.arange(1, g)    # new one is in i genomes with probability ~ 1/i
            carriers = rng.choice(np.arange(1, g), size=len(sites), p=w / w.sum())
        # the new letter goes into `carriers` randomly chosen genomes, the reference included
        rank = np.argsort(rng.random((g, len(sites))), axis=0)
        for k in range(g):
            hit = rank[k] < carriers
            calls[k, sites[hit]] = other[hit]
        tabs = {"syn": np.zeros((4, n), bool), "strand": np.zeros(n, np.int8),
                "gene": np.full(n, -1, np.int32), "gc3": np.zeros(0)}
        cache = {"p2": p2, "tabs": tabs, "covered": np.zeros(n, np.int32)}
        rows, _ = fit_species.run_variant("made up", "test", calls, np.array([0]), "main", {}, cache)
        pick = [r for r in rows if r[3] == "intergenic" and r[4] == "all" and r[5] == "plain"]
        slopes = {(r[6], r[7]): float(r[15]) for r in pick}
        return slopes, float(pick[0][10])

    def test_major_allele_always_follows_pattern(self):
        s, _ = self.population("always_major")
        self.assertAlmostEqual(s[("major_allele", "whole")], 1.0, delta=0.12)
        self.assertAlmostEqual(s[("major_allele", "two_turn")], 1.0, delta=0.2)
        self.assertAlmostEqual(s[("major_allele", "one_turn")], 1.0, delta=0.2)
        self.assertAlmostEqual(s[("major_allele", "control_whole")], 0.0, delta=0.12)

    def test_older_allele_follows_pattern_neutral_spectrum(self):
        # the realistic case: the literal slope stops at the ceiling, the weighted one near 1
        s, ceiling = self.population("neutral")
        self.assertLess(ceiling, 0.6)
        self.assertAlmostEqual(s[("major_allele", "whole")], ceiling, delta=0.1)
        self.assertAlmostEqual(s[("frequency_weighted", "whole")], 1.0, delta=0.15)
        self.assertAlmostEqual(s[("frequency_weighted", "control_whole")], 0.0, delta=0.15)

    def test_major_allele_by_coin_toss(self):
        s, _ = self.population("coin")
        self.assertAlmostEqual(s[("major_allele", "whole")], 0.0, delta=0.12)
        self.assertAlmostEqual(s[("frequency_weighted", "whole")], 0.0, delta=0.15)


class KnownAnswerControl(unittest.TestCase):
    """decay_sim.simulate: the made-up SNPs must have the properties its docstring states."""

    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(11)
        n, length = 20, 60_000
        cls.ref = rng.integers(0, 4, length).astype(np.uint8)
        calls = np.tile(cls.ref, (n, 1))
        real = rng.choice(length, 6000, replace=False)           # "real" variable sites
        for p in real:
            rows = rng.choice(np.arange(1, n), rng.integers(1, 6), replace=False)
            calls[rows, p] = (cls.ref[p] + 1) % 4
        calls[rng.random(calls.shape) < 0.10] = 4                # uncalled cells
        calls[0] = cls.ref                                       # the reference is fully called
        cls.calls, cls.n_real = calls, 6000
        cls.sims = {sc: decay_sim.simulate(calls, np.random.default_rng([5, j]), sc)
                    for j, sc in enumerate(decay_sim.SCENARIOS)}

    def columns(self, sim):
        """Planted columns: position, count of the old letter, count of the new letter, new letter."""
        differs = (sim != self.ref[None, :]) & (sim != 4)
        pos = np.nonzero(differs.any(axis=0))[0]
        old = ((sim[:, pos] == self.ref[pos][None, :])).sum(axis=0)
        new = differs[:, pos].sum(axis=0)
        letter = np.where(differs[:, pos], sim[:, pos], 0).max(axis=0)
        return pos, old, new, letter, differs

    def test_mask_kept_and_two_letters_only(self):
        for sim in self.sims.values():
            self.assertTrue(np.array_equal(sim == 4, self.calls == 4))
            pos, old, new, letter, differs = self.columns(sim)
            # every planted column holds the old letter and exactly one new letter
            only_new = np.where(differs[:, pos], sim[:, pos], letter[None, :])
            self.assertTrue((only_new == letter[None, :]).all())
            self.assertTrue((letter != self.ref[pos]).all())
            # as many planted sites as the input has variable ones (a few can vanish
            # when every carrier is uncalled)
            self.assertLessEqual(len(pos), self.n_real)
            self.assertGreater(len(pos), 0.9 * self.n_real)

    def test_real_snps_are_not_carried_over(self):
        real = ((self.calls != self.ref[None, :]) & (self.calls != 4)).any(axis=0)
        for sim in self.sims.values():
            pos = self.columns(sim)[0]
            self.assertLess(real[pos].mean(), 0.15)              # chance overlap is 10%

    def test_old_letter_is_usually_the_common_one_only_in_the_first_scenario(self):
        share = {}
        for sc, sim in self.sims.items():
            pos, old, new, letter, _ = self.columns(sim)
            decided = old != new
            share[sc] = (old > new)[decided].mean()
        # carriers of the new letter ~ 1/k among 20 genomes: P(k < 10) = 0.80
        self.assertAlmostEqual(share["old_letter_follows"], 0.80, delta=0.03)
        self.assertAlmostEqual(share["no_relation"], 0.50, delta=0.03)

    def test_two_thirds_of_new_letters_are_transitions(self):
        pos, old, new, letter, _ = self.columns(self.sims["old_letter_follows"])
        transition = (letter + 2) % 4 == self.ref[pos]           # A<->G, C<->T
        self.assertAlmostEqual(transition.mean(), 2 / 3, delta=0.03)


class OutgroupPieces(unittest.TestCase):
    """Section 3: the pieces of outgroup.py on hand-made inputs."""

    def test_kind_of_letter_change(self):
        import fit_outgroup
        letters = {x: i for i, x in enumerate("ACGT")}
        want = {"AT": "at_cg", "TA": "at_cg", "CG": "at_cg", "GC": "at_cg",
                "AC": "to_gc", "AG": "to_gc", "TC": "to_gc", "TG": "to_gc",
                "CA": "to_at", "CT": "to_at", "GA": "to_at", "GT": "to_at"}
        got = fit_outgroup.change_kind([letters[k[0]] for k in want], [letters[k[1]] for k in want])
        self.assertEqual(list(got), list(want.values()))
        # the same change read on the other strand is of the same kind
        comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
        for k, v in want.items():
            self.assertEqual(want[comp[k[0]] + comp[k[1]]], v)

    def test_spectrum_matches_direct_integration(self):
        from math import comb
        from scipy.integrate import quad
        for n, g in ((10, -6.0), (10, 0.05), (23, 2.5), (40, -0.7), (40, 9.0)):
            b = O.spectrum(n, [g])[0]
            for k in (1, 2, n // 2, n - 1):
                def f(x):
                    return (comb(n, k) * x ** (k - 1) * (1 - x) ** (n - k - 1)
                            * (1 - np.exp(-g * (1 - x))) / (1 - np.exp(-g)))
                self.assertAlmostEqual(b[k - 1] / quad(f, 0, 1, epsabs=1e-13, epsrel=1e-11)[0], 1, places=8)
        np.testing.assert_allclose(O.spectrum(7, [0.0])[0], 1 / np.arange(1, 7))      # no selection: 1 / k

    def test_projection_is_the_hypergeometric_chance(self):
        from math import comb
        h = O.projection([12, 12, 9], [3, 11, 4], m=10)
        for j in range(1, 10):
            want = comb(3, j) * comb(9, 10 - j) / comb(12, 10) if j <= 3 and 10 - j <= 9 else 0
            self.assertAlmostEqual(h[0, j - 1], want)
        self.assertAlmostEqual(h[1].sum(), 10 / 12)              # 11 of 12 derived: the odd one is drawn 10 times in 12
        self.assertEqual(h[2].sum(), 0)                          # fewer than 10 genomes: not used
        w, s = O.project([12], [3], m=10)
        self.assertAlmostEqual(w[0], h[0].sum())
        self.assertAlmostEqual(s[0], sum(h[0, j - 1] * j / 10 for j in range(1, 10)))

    def test_ancestral_letter_needs_agreeing_outgroups_and_one_of_the_two_letters(self):
        first = np.array([0, 0, 0, 0, 0], dtype=np.uint8)
        second = np.array([2, 2, 2, 2, 2], dtype=np.uint8)
        outs = np.array([[0, 2, 0, 1, 4],
                         [0, 2, 2, 1, 0]], dtype=np.uint8)
        np.testing.assert_array_equal(O.polarise(first, second, outs), [0, 2, 4, 4, 4])
        np.testing.assert_array_equal(O.polarise(first, second, outs[:1]), [0, 2, 0, 4, 4])

    def test_outgroup_codon_check_on_both_strands(self):
        rng = np.random.default_rng(3)
        ref = rng.integers(0, 4, 60).astype(np.uint8)
        genes = [(3, 20, 1), (30, 47, -1)]
        tabs = {"gene": np.full(60, -1), "strand": np.zeros(60, dtype=np.int8)}
        tabs["gene"][3:21], tabs["strand"][3:21] = 0, 1
        tabs["gene"][30:48], tabs["strand"][30:48] = 1, -1
        # forward gene: codon 6,7,8 -> third position 8. reverse gene: codons run from 47 down,
        # so 47,46,45 is a codon and its third position is 45.
        np.testing.assert_array_equal(O.codon_partners(np.array([8, 45, 6, 46]), tabs, genes),
                                      [[6, 47, 7, 47], [7, 46, 8, 45]])
        out = ref.copy()
        out[7] = (out[7] + 1) % 4                                 # another letter inside codon 6-8
        out[46] = 4                                               # not lined up inside codon 45-47
        np.testing.assert_array_equal(O.same_codon(out, ref, np.array([8, 45, 11, 42]), tabs, genes),
                                      [False, False, True, True])

    def test_frequency_difference_and_mk_ratio_by_hand(self):
        # 4 SNPs among 10 genomes (projection to 10 changes nothing)
        n = np.array([10, 10, 10, 10])
        k = np.array([2, 6, 3, 1])
        d = np.array([0.5, 0.3, -0.4, -0.01])                     # sizes 0.5 and 0.4 are the top half
        blocks = np.array([0, 0, 1, 1])
        w = np.ones((3, 2))
        r = O.frequency_difference(n, k, d, blocks, 2, w)
        self.assertAlmostEqual(r["value"], 0.2 - 0.3)
        self.assertEqual((r["n_improving"], r["n_worsening"]), (1, 1))
        r = O.frequency_difference(n, k, d, blocks, 2, w, top_half=False)
        self.assertAlmostEqual(r["value"], 0.4 - (0.3 + 0.1) / 2)
        mk = O.mk_ratio(np.array([1.0, 1, 1, -1]), np.array([0, 0, 1, 1]), d, blocks, 2, w)
        self.assertAlmostEqual(mk["value"], np.log((3 / 1) / (2 / 2)))
        np.testing.assert_allclose(mk["draws"], mk["value"])      # every block counted once: no change

    def test_miscall_share(self):
        species = np.array([0] * 100 + [2] * 50)
        outgroup = np.array([0] * 90 + [2] * 10 + [2] * 45 + [0] * 5)
        e = O.miscall_table(species, outgroup)
        self.assertAlmostEqual(e[0, 2], 0.10)
        self.assertAlmostEqual(e[2, 0], 0.10)
        # SNP called "old A, new G": wrong if it was really G and the outgroups changed to A
        self.assertAlmostEqual(O.miscall_share(e, np.array([0]), np.array([2]))[0], 0.10 / (0.10 + 0.90))


class SelectionSlope(unittest.TestCase):
    """Section 3, test B: SNPs drawn from the formula with a known slope."""

    @staticmethod
    def population(rng, slope, wrong_share, size=40000, n=30):
        base = np.array([1 / j + 0.6 / (n - j) for j in range(1, n)])    # not the textbook spectrum
        d = rng.normal(-0.15, 0.4, size)                          # more worsening than improving changes
        gi = np.rint((slope * d - O.GRID[0]) / O.GAMMA_STEP).astype(int)
        table = O.spectrum(n, O.GRID) * np.arange(1, n)[None, :] * base[None, :]
        cdf = np.cumsum(table[gi], axis=1)
        k = (rng.random(size)[:, None] * cdf[:, -1:] > cdf).sum(axis=1) + 1
        wrong = rng.random(size) < wrong_share
        k, d = np.where(wrong, n - k, k), np.where(wrong, -d, d)
        keep = (k >= 2) & (k <= n - 2)
        return np.full(size, n)[keep], k[keep], d[keep]

    def fit(self, slope, wrong_share, assumed):
        rng = np.random.default_rng([11, int(slope * 10), int(wrong_share * 100)])
        n, k, d = self.population(rng, slope, wrong_share)
        f = O.SelectionFit(n, k, d, assumed)
        f.fit()
        blocks = rng.integers(0, 50, len(n))
        weights = rng.multinomial(50, np.full(50, 1 / 50), size=200).astype(float)
        return f.slope, f.draws(blocks, 50, weights).std(ddof=1)

    def test_no_selection_gives_zero_and_selection_gives_its_slope(self):
        for slope in (0.0, 1.0):
            est, se = self.fit(slope, 0.0, 0.0)
            self.assertLess(abs(est - slope), 3 * se)
            self.assertLess(se, 0.15)

    def test_wrongly_called_ancestral_letters(self):
        est, se = self.fit(0.0, 0.05, 0.05)                       # allowed for: still zero
        self.assertLess(abs(est), 3 * se)
        ignored, _ = self.fit(0.0, 0.05, 0.0)                     # ignored: a slope appears from nothing
        self.assertGreater(ignored, est + 0.08)
        est, se = self.fit(1.0, 0.05, 0.05)
        self.assertLess(abs(est - 1.0), 3 * se)

    def test_one_step_bootstrap_matches_refitting(self):
        rng = np.random.default_rng(12)
        n, k, d = self.population(rng, 1.0, 0.0, size=6000)
        blocks = rng.integers(0, 30, len(n))
        weights = rng.multinomial(30, np.full(30, 1 / 30), size=8).astype(float)
        f = O.SelectionFit(n, k, d, 0.0)
        f.fit()
        one_step = f.draws(blocks, 30, weights)
        for i in range(len(weights)):
            rows = np.repeat(np.arange(len(n)), weights[i][blocks].astype(int))
            g = O.SelectionFit(n[rows], k[rows], d[rows], 0.0)
            g.rho = f.rho[rows]                                   # held fixed, as in the one-step version
            g.z, g.sd = f.z[rows], f.sd
            g.fit()
            self.assertAlmostEqual(g.slope, one_step[i], delta=0.08)


class OutgroupKnownAnswer(unittest.TestCase):
    """The made-up tables of outgroup_sim.py have the properties the write-up states."""

    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(41)
        cls.ref = rng.integers(0, 4, 60000).astype(np.uint8)
        calls = np.tile(cls.ref, (20, 1))
        calls[5, 1000:3000] = 4
        vary = rng.choice(60000, 3000, replace=False)
        calls[3, vary] = (calls[3, vary] + 1) % 4                 # 3000 real variable sites
        outs = np.tile(cls.ref, (2, 1))
        outs[1, 40000:] = 4
        cls.calls, cls.outs = calls, outs
        cls.fourfold = np.arange(60000) % 3 == 2
        cls.change = staticmethod(lambda pos, old, new: np.where(new > old, 1.5, -1.5))
        cls.sims = {sc: outgroup_sim.simulate(calls, outs, cls.fourfold, np.random.default_rng([42, j]), sc,
                                              0.05, cls.change, disagree=0.2)
                    for j, sc in enumerate(outgroup_sim.SCENARIOS)}

    def test_masks_are_kept(self):
        for sim, out in self.sims.values():
            np.testing.assert_array_equal(sim == 4, self.calls == 4)
            np.testing.assert_array_equal(out == 4, self.outs == 4)

    def test_changes_between_species_are_at_fourfold_sites_at_the_given_rate(self):
        for sc, (sim, out) in self.sims.items():
            # every lined-up genome carries a new letter
            in_species = ((sim != self.ref[None, :]) | (sim == 4)).all(axis=0)
            snp_site = ((sim != self.ref[None, :]) & (sim != 4)).any(axis=0) & ~in_species
            in_outgroups = (out[0] != self.ref) & (out[0] != 4) & ~snp_site
            self.assertTrue(self.fourfold[in_species].all() and self.fourfold[in_outgroups].all())
            total = in_species.sum() + in_outgroups.sum()
            self.assertAlmostEqual(total / self.fourfold.sum(), 0.05, delta=0.004)
            share_out = in_outgroups.sum() / total
            self.assertAlmostEqual(share_out, 0.5 if sc == "decay_outgroups_changed" else 0.0, delta=0.02)

    def test_decay_snps_ignore_fit_and_selection_snps_follow_it(self):
        mean, up = {}, {}
        for sc, (sim, out) in self.sims.items():
            new = (sim != self.ref[None, :]) & (sim != 4)
            k = new.sum(axis=0)
            snp = np.nonzero((k > 0) & (k < 19))[0]
            letter = sim[new.argmax(axis=0)[snp], snp]
            improving = letter > self.ref[snp]
            up[sc] = improving.mean()
            mean[sc] = k[snp][improving].mean() - k[snp][~improving].mean()
        # what the formula says for gamma = +1.5 against -1.5 among 20 genomes (k = 1 .. 18 counted)
        b = O.spectrum(20, [1.5, -1.5])[:, :18]
        k18 = np.arange(1, 19)
        want_mean = (b[0] * k18).sum() / b[0].sum() - (b[1] * k18).sum() / b[1].sum()
        want_up = b[0].sum() / (b[0].sum() + b[1].sum())
        for sc in ("decay", "decay_outgroups_changed", "decay_outgroups_noisy", "decay_snps_shared"):
            self.assertAlmostEqual(mean[sc], 0, delta=0.5)
        self.assertAlmostEqual(mean["selection"], want_mean, delta=0.5)
        self.assertAlmostEqual(up["decay"], 0.5, delta=0.03)
        self.assertAlmostEqual(up["selection"], want_up, delta=0.03)


    def test_unreliable_outgroups_disagree_as_often_as_asked(self):
        for sc in ("decay", "decay_outgroups_noisy", "decay_snps_shared"):
            sim, out = self.sims[sc]
            new = (sim != self.ref[None, :]) & (sim != 4)
            k = new.sum(axis=0)
            snp = (k >= 2) & (k <= 17) & (out[0] != 4) & (out[1] != 4)      # as counted: rarer letter in >= 2
            share = (out[0] != out[1])[snp].mean()
            self.assertAlmostEqual(share, 0.0 if sc == "decay" else 0.2, delta=0.03)
        # shared SNPs: an outgroup shows the new letter more often the commoner that letter is
        sim, out = self.sims["decay_snps_shared"]
        new = (sim != self.ref[None, :]) & (sim != 4)
        k = new.sum(axis=0)
        shows = (out[0] != self.ref)
        self.assertGreater(shows[(k >= 10) & (k <= 17)].mean(), 3 * shows[(k >= 2) & (k <= 4)].mean())
        sim, out = self.sims["decay_outgroups_noisy"]
        new = (sim != self.ref[None, :]) & (sim != 4)
        k = new.sum(axis=0)
        shows = (out[0] != self.ref)
        self.assertAlmostEqual(shows[(k >= 10) & (k <= 17)].mean(), shows[(k >= 2) & (k <= 4)].mean(), delta=0.05)


class Scan(unittest.TestCase):
    def test_single_repeat_array_fails_the_two_halves_check(self):
        import scan_stats
        rng = np.random.default_rng(21)
        genome = rng.integers(0, 4, 2_000_000).astype(np.uint8)
        unit = rng.integers(0, 4, 22).astype(np.uint8)
        array = np.tile(unit, 12000 // 22 + 1)[:12000]
        redraw = rng.random(12000) < 0.10
        array[redraw] = rng.integers(0, 4, int(redraw.sum()))
        genome[700_000:712_000] = array                 # one 12-kb array of an imperfect 22-bp repeat
        curves, _ = P.contig_curves([("g", genome)])
        m = scan_stats.measure_variant(curves.__getitem__, "main")
        band = scan_stats.VARIANTS["main"][2]
        self.assertTrue(scan_stats.READINGS["two_turn_z8"](m, band))            # fools the plain reading
        self.assertFalse(scan_stats.READINGS["two_turn_z8_both_halves"](m, band))

    def test_genome_wide_wave_passes_the_two_halves_check(self):
        import scan_stats
        rng = np.random.default_rng(22)
        genome = synth.planted(2_000_000, rng, period2=21.6, amp2=0.05, amp1=0.05, coherence=1500)
        curves, _ = P.contig_curves([("g", genome)])
        m = scan_stats.measure_variant(curves.__getitem__, "main")
        band = scan_stats.VARIANTS["main"][2]
        self.assertTrue(scan_stats.READINGS["two_turn_z8_both_halves"](m, band))


if __name__ == "__main__":
    unittest.main(verbosity=1)
