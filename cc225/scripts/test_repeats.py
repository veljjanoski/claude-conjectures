"""Unit tests for repeats.py.  Run:  python -I -m unittest discover -s scripts -p "test_*.py"
(from the cc225 folder)."""
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import repeats as R


def rand_dna(rng, n, gc=0.35):
    return "".join(rng.choices("ACGT", weights=[(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2], k=n))


def naive_sites(seq, max_mm):
    """Slow reference: every (start, strand) with its best variant."""
    out = []
    for p in range(len(seq) - 17):
        for strand in "+-":
            w = seq[p:p + 18] if strand == "+" else R.revcomp(seq[p:p + 18])
            best = min((sum(a != b for a, b in zip(w[:16], v)), vi) for vi, v in enumerate(R.VARIANTS))
            if best[0] <= max_mm:
                out.append((p, strand, best[1], best[0], w[16:18]))
    return sorted(out)


def mutate(s, positions, rng):
    s = list(s)
    for i in positions:
        s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
    return "".join(s)


class TestVariants(unittest.TestCase):
    def test_the_five_sequences(self):
        self.assertEqual(len(R.VARIANTS), 5)
        self.assertTrue(all(len(v) == 16 for v in R.VARIANTS))
        self.assertEqual(R.CLASS_OF, ("marine", "marine", "marine", "chryseo", "chryseo"))

    def test_classes_cannot_be_confused_at_two_mismatches(self):
        # a site within 2 of a marine sequence cannot be within 2 of a Chryseobacterium one
        for m in R.MARINE:
            for c in R.CHRYSEO:
                self.assertGreaterEqual(sum(a != b for a, b in zip(m, c)), 5)


class TestMapper(unittest.TestCase):
    def test_matches_naive_reference(self):
        rng = random.Random(1)
        seq = rand_dna(rng, 3000)
        # plant exact, 1-, 2-, 3- and 4-mismatch copies on both strands
        plants = []
        pos = 100
        for vi, v in enumerate(R.VARIANTS):
            for k in range(5):
                unit = mutate(v, rng.sample(range(16), k), rng) + ("AT" if k % 2 == 0 else "GC")
                if (vi + k) % 2:
                    unit = R.revcomp(unit)
                seq = seq[:pos] + unit + seq[pos + 18:]
                plants.append(pos)
                pos += 97
        for mm in (0, 1, 2, 3):
            self.assertEqual(R.raw_sites(seq, mm), naive_sites(seq, mm))
        self.assertTrue(set(p for p, *_ in R.raw_sites(seq, 3)) >= set(plants[i] for i in range(len(plants)) if i % 5 < 4))

    def test_strand_and_tail(self):
        v = R.MARINE[0]
        seq = "C" * 30 + v + "AT" + "C" * 30
        self.assertEqual(R.raw_sites(seq, 0), [(30, "+", 0, 0, "AT")])
        self.assertEqual(R.raw_sites(R.revcomp(seq), 0), [(30, "-", 0, 0, "AT")])

    def test_n_never_matches_and_short_contig(self):
        v = R.CHRYSEO[0]
        seq = "G" * 20 + v[:5] + "N" + v[6:] + "AT" + "G" * 20
        self.assertEqual([s[3] for s in R.raw_sites(seq, 3)], [1])
        self.assertEqual(R.raw_sites("ACGT", 3), [])
        self.assertEqual(R.raw_sites(v + "A", 3), [])           # no room for two letters after it
        self.assertEqual(len(R.raw_sites(v + "AT", 0)), 1)

    def test_lower_case_and_bytes(self):
        v = R.MARINE[2]
        seq = "g" * 10 + v.lower() + "at" + "g" * 10
        self.assertEqual(R.raw_sites(seq, 0), [(10, "+", 2, 0, "AT")])
        self.assertEqual(R.raw_sites(seq.encode(), 0), [(10, "+", 2, 0, "AT")])


class TestCallSites(unittest.TestCase):
    def test_rule_options(self):
        raw = [(100, "+", 0, 0, "AT"), (300, "+", 0, 2, "AT"), (500, "-", 3, 3, "AT"),
               (700, "+", 4, 1, "GT"), (900, "-", 1, 2, "AT")]
        kept, dropped = R.call_sites(raw)
        self.assertEqual([s[0] for s in kept], [100, 300, 900])
        self.assertEqual(dropped, 0)
        self.assertEqual([s[0] for s in R.call_sites(raw, max_mm=3)[0]], [100, 300, 500, 900])
        self.assertEqual([s[0] for s in R.call_sites(raw, need_at=False)[0]], [100, 300, 700, 900])
        self.assertEqual([s[0] for s in R.call_sites(raw, classes=("chryseo",), max_mm=3, need_at=False)[0]], [500, 700])

    def test_overlap_keeps_fewest_mismatches(self):
        raw = [(100, "+", 0, 2, "AT"), (105, "+", 0, 1, "AT"), (117, "-", 0, 1, "AT"), (123, "+", 0, 0, "AT")]
        kept, dropped = R.call_sites(raw)
        # 123 (0 mismatches) first; 105 overlaps 123? 105+18=123 -> touching, not overlapping; 117 and 100 overlap kept ones
        self.assertEqual([s[0] for s in kept], [105, 123])
        self.assertEqual(dropped, 2)


class TestArrays(unittest.TestCase):
    def sites(self, starts, strand="+", vi=0):
        return [(s, strand, vi, 0, "AT") for s in starts]

    def test_three_or_more_within_4kb(self):
        s = self.sites([0, 4000, 8000, 12001, 13000])
        arrays = R.call_arrays(s)
        self.assertEqual([[x[0] for x in a] for a in arrays], [[0, 4000, 8000]])
        self.assertEqual(R.call_arrays(self.sites([0, 4001, 8000])), [])
        self.assertEqual(len(R.call_arrays(self.sites([0, 100]))), 0)
        self.assertEqual(len(R.call_arrays(self.sites([0, 100]), min_n=2)), 1)

    def test_gap_measure(self):
        s = self.sites([0, 4010, 8020])
        self.assertEqual(R.call_arrays(s), [])
        self.assertEqual(len(R.call_arrays(s, measure="gap")), 1)        # 3992 letters between footprints

    def test_strands_are_separate_and_minus_is_reversed(self):
        s = self.sites([0, 1000, 2000], "+") + self.sites([500, 1500, 2500], "-")
        arrays = R.call_arrays(s)
        self.assertEqual(len(arrays), 2)
        minus = [a for a in arrays if a[0][1] == "-"][0]
        self.assertEqual([x[0] for x in minus], [2500, 1500, 500])
        mixed = self.sites([0, 2000], "+") + self.sites([1000], "-")
        self.assertEqual(R.call_arrays(mixed), [])

    def test_same_class_option(self):
        s = self.sites([0, 1000], vi=0) + self.sites([2000, 3000], vi=3)
        self.assertEqual(len(R.call_arrays(s)), 1)
        self.assertEqual(len(R.call_arrays(s, same_class=True)), 0)


class TestHamming(unittest.TestCase):
    def test_hits(self):
        w = "TTTT" + "AAAGTTCAAATAAACG" + "TTTT" + "AAAGTTCAAATCCCCG"
        self.assertEqual(R.hamming_hits(w, R.MARINE[0], 0), [(4, 0)])
        self.assertEqual(R.hamming_hits(w, R.MARINE[0], 3), [(4, 0), (24, 3)])
        self.assertEqual(R.hamming_hits("ACGT", R.MARINE[0], 3), [])


if __name__ == "__main__":
    unittest.main()
