"""Unit tests for the counting rules in collect.py, halfsite.py and
cassette_pairs.py (made-up sequences; no downloaded data needed).
Run from the cc225 folder:  python -I -m unittest discover -s scripts -p "test_*.py"
"""
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import cassette_pairs as C
import collect
import halfsite as H
import repeats as R


def rand_dna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


class TestQuadrant(unittest.TestCase):
    def test_plus_gene(self):
        q = collect.quadrant
        self.assertEqual(q(10000, 10600, "+", 10600, "+"), "dn_same")        # starts right after the gene
        self.assertEqual(q(10000, 10600, "+", 18582, "-"), "dn_anti")        # last footprint inside 8,000
        self.assertIsNone(q(10000, 10600, "+", 18583, "+"))                  # one letter too far
        self.assertEqual(q(10000, 10600, "+", 9982, "+"), "up_same")
        self.assertEqual(q(10000, 10600, "+", 2000, "-"), "up_anti")
        self.assertIsNone(q(10000, 10600, "+", 1999, "-"))
        self.assertIsNone(q(10000, 10600, "+", 9990, "+"))                   # touches the gene
        self.assertIsNone(q(10000, 10600, "+", 10300, "+"))                  # inside the gene

    def test_minus_gene_is_the_mirror_image(self):
        q = collect.quadrant
        self.assertEqual(q(10000, 10600, "-", 9982, "-"), "dn_same")
        self.assertEqual(q(10000, 10600, "-", 9982, "+"), "dn_anti")
        self.assertEqual(q(10000, 10600, "-", 10600, "-"), "up_same")
        self.assertEqual(q(10000, 10600, "-", 12000, "+"), "up_anti")

    def test_mirror_symmetry_on_random_cases(self):
        rng = random.Random(3)
        L = 40000
        for _ in range(300):
            gs = rng.randrange(9000, 30000)
            ge = gs + rng.randrange(300, 900)
            pos = rng.randrange(0, L - 18)
            gst, sst = rng.choice("+-"), rng.choice("+-")
            flip = {"+": "-", "-": "+"}
            a = collect.quadrant(gs, ge, gst, pos, sst)
            b = collect.quadrant(L - ge, L - gs, flip[gst], L - pos - 18, flip[sst])
            self.assertEqual(a, b)


class TestSsrRule(unittest.TestCase):
    def record(self, length, hits, partial=(0, 0)):
        return {"hits": hits, "genes": [[0, 100, 100 + 3 * length + 3, "+", partial[0], partial[1], "ATG"]],
                "resolvase_genes": {"0": {"protein": "M" * length, "up": ""}}}

    def test_intact_small(self):
        g = collect.ssr_genes(self.record(200, [[0, "PF00239", 140.0, 139.5, 2, 145, 3, 140]]))[0]
        self.assertTrue(g["intact"])
        self.assertEqual(g["kind"], "small")

    def test_large_fragment_short_and_weak(self):
        large = collect.ssr_genes(self.record(520, [[0, "PF00239", 80.0, 80.0, 3, 145, 6, 150],
                                                    [0, "PF07508", 60.0, 60.0, 1, 100, 200, 300]]))[0]
        self.assertEqual((large["kind"], large["intact"]), ("large", False))
        frag = collect.ssr_genes(self.record(110, [[0, "PF00239", 88.0, 88.0, 2, 103, 3, 100]]))[0]
        self.assertFalse(frag["intact"])                                  # too short, profile not covered
        tail = collect.ssr_genes(self.record(180, [[0, "PF00239", 50.0, 50.0, 89, 145, 4, 60]]))[0]
        self.assertFalse(tail["intact"])                                  # catalytic end of the profile missing
        cut = collect.ssr_genes(self.record(200, [[0, "PF00239", 140.0, 139.5, 2, 145, 3, 140]], partial=(0, 1)))[0]
        self.assertFalse(cut["intact"])
        self.assertEqual(collect.ssr_genes(self.record(200, [[0, "PF00239", 20.0, 20.0, 2, 145, 3, 140]])), {})


class TestHalfSite(unittest.TestCase):
    def upstream(self, distance, unit, rng):
        """400 letters before a gene with `unit` on the opposite strand, its first
        letter `distance` letters from the gene."""
        up = list(rand_dna(rng, 400).replace("A", "C"))        # no chance look-alikes
        placed = R.revcomp(unit)
        end = 400 - distance                                   # exclusive index of the letter nearest the gene
        up[end - len(unit):end] = placed
        return "".join(up)

    def test_found_on_reverse_strand_in_window(self):
        rng = random.Random(5)
        up = self.upstream(89, R.MARINE[0] + "GT", rng)
        hits = H.scan_upstream(up)
        self.assertEqual(hits[("60-200", "reverse", "marine")], (0, 89, "GT"))
        self.assertIsNone(hits[("60-200", "reverse", "chryseo")])
        self.assertIsNone(hits[("60-200", "forward", "marine")])
        self.assertIsNone(hits[("0-60", "reverse", "marine")])
        self.assertEqual(hits[("0-400", "reverse", "marine")][:2], (0, 89))

    def test_window_edges(self):
        rng = random.Random(6)
        self.assertEqual(H.scan_upstream(self.upstream(60, R.CHRYSEO[0] + "AT", rng))[("60-200", "reverse", "chryseo")][:2], (0, 60))
        self.assertEqual(H.scan_upstream(self.upstream(184, R.CHRYSEO[0] + "AT", rng))[("60-200", "reverse", "chryseo")][:2], (0, 184))
        self.assertIsNone(H.scan_upstream(self.upstream(185, R.CHRYSEO[0] + "AT", rng))[("60-200", "reverse", "chryseo")])
        self.assertIsNone(H.scan_upstream(self.upstream(59, R.CHRYSEO[0] + "AT", rng))[("60-200", "reverse", "chryseo")])

    def test_forward_strand_control(self):
        rng = random.Random(7)
        up = list(rand_dna(rng, 400).replace("A", "C"))
        up[250:266] = R.MARINE[0]                               # on the gene's own strand, 134-149 letters away
        hits = H.scan_upstream("".join(up))
        self.assertIsNone(hits[("60-200", "reverse", "marine")])
        self.assertEqual(hits[("60-200", "forward", "marine")][:2], (0, 134))

    def test_mismatch_limit(self):
        rng = random.Random(8)
        unit = list(R.MARINE[0])
        for i in (1, 5, 9, 13):
            unit[i] = "C" if unit[i] != "C" else "G"
        hit = H.scan_upstream(self.upstream(100, "".join(unit) + "AT", rng))[("60-200", "reverse", "marine")]
        self.assertEqual(hit[0], 4)                             # recorded; the summary applies the limit


class TestCassettePairs(unittest.TestCase):
    def anchor(self, acc, up, down, foot=R.MARINE[0] + "AT", kind="marine", start=1000):
        return C.Anchor([acc, "c1", str(start), "+", kind, "1", up, foot, down])

    def make(self, n_families=30, boundary=0, seed=1, related_before=False):
        """Pairs of copies in two genomes: the same cassette after the AT from
        letter `boundary` + 1 on, unrelated before it."""
        rng = random.Random(seed)
        anchors = []
        for f in range(n_families):
            cassette = rand_dna(rng, 330)
            shared_up = rand_dna(rng, 330)
            for g in ("G1", "G2"):
                down = rand_dna(rng, boundary) + cassette[boundary:]
                if related_before and g == "G2":                # not an exact duplicate of G1's copy
                    down = down[:320] + ("A" if down[320] != "A" else "C") + down[321:]
                up = shared_up if related_before else rand_dna(rng, 330)
                anchors.append(self.anchor(g, up, down, start=1000 + 5000 * f))
        return anchors

    def test_step_at_the_AT(self):
        s, profile, pairs = C.run("t", self.make(), draws=3)
        self.assertEqual(s[4], 30)                              # one pair per family
        self.assertEqual(s[8], "100.0")                         # 7 letters after the AT
        self.assertLess(float(s[6]), 40)                        # 10 letters before the repeat: chance
        self.assertEqual(len(pairs), 30)

    def test_boundary_inside_the_cassette_is_not_called_a_step(self):
        s, _, _ = C.run("t", self.make(boundary=40), draws=3)
        self.assertEqual(s[4], 30)
        self.assertLess(float(s[8]), 45)                        # copies do not yet match right after the AT

    def test_related_upstream_is_excluded_and_same_genome_too(self):
        s, _, _ = C.run("t", self.make(related_before=True), draws=2)
        self.assertEqual((s[3], s[4]), (30, 0))                 # families exist, no qualifying pair
        rng = random.Random(9)
        cassette = rand_dna(rng, 330)
        same = [self.anchor("G1", rand_dna(rng, 330), cassette, start=1000),
                self.anchor("G1", rand_dna(rng, 330), cassette, start=90000)]
        self.assertEqual(C.run("t", same, draws=2)[0][4], 0)

    def test_mirror_and_duplicates_and_offsets(self):
        rng = random.Random(10)
        left = rand_dna(rng, 330)
        a = [self.anchor("G1", left, rand_dna(rng, 330)), self.anchor("G2", left, rand_dna(rng, 330)),
             self.anchor("G3", left, rand_dna(rng, 330))]
        a.append(self.anchor("G4", a[0].up, a[0].down))         # exact duplicate of the first: counted once
        s, _, _ = C.run("t", a, draws=2, mirror=True)
        self.assertEqual((s[2], s[4]), (3, 1))
        self.assertEqual(s[6], "100.0")                         # before the repeat the copies match
        self.assertEqual(C.run("t", a, draws=2)[0][4], 0)       # the unswapped program finds nothing
        # an insertion of 5 letters between the AT and the window: still a match, other offset
        cassette = rand_dna(rng, 330)
        shifted = cassette[:50] + "ACGTA" + cassette[50:325]
        b = [self.anchor("G1", rand_dna(rng, 330), cassette), self.anchor("G2", rand_dna(rng, 330), shifted)]
        s, _, pairs = C.run("t", b, draws=1)
        self.assertEqual(s[4], 1)
        self.assertEqual(abs(pairs[0][9]), 5)

    def test_duplicate_in_two_genomes_still_pairs_with_a_copy_in_one_of_them(self):
        # copy X only in G1; copy Y identical in G1 and G2: X and Y(G2) are from different genomes
        rng = random.Random(12)
        cassette = rand_dna(rng, 330)
        y_up = rand_dna(rng, 330)
        y_down = cassette[:320] + rand_dna(rng, 10)
        a = [self.anchor("G1", rand_dna(rng, 330), cassette, start=1000),
             self.anchor("G1", y_up, y_down, start=50000),
             self.anchor("G2", y_up, y_down, start=70000)]
        s, _, _ = C.run("t", a, draws=1)
        self.assertEqual((s[2], s[4]), (2, 1))
        self.assertEqual(C.run("t", a[:2], draws=1)[0][4], 0)   # without G2's copy: same genome only

    def test_thirty_shared_words_is_the_limit(self):
        rng = random.Random(11)
        base = rand_dna(rng, 330)

        def with_shared_run(n_words):
            L = n_words + 14                                    # a run of L equal letters gives L - 14 shared words
            other = list(rand_dna(rng, 330))
            other[150:150 + L] = base[150:150 + L]
            # make the letters around the run differ so the run is exactly L long
            for p in (149, 150 + L):
                other[p] = "A" if base[p] != "A" else "C"
            return "".join(other)

        for n_words, expect in ((30, 1), (29, 0)):
            a = [self.anchor("G1", rand_dna(rng, 330), base), self.anchor("G2", rand_dna(rng, 330), with_shared_run(n_words))]
            self.assertEqual(C.run("t", a, draws=1)[0][3], expect)


if __name__ == "__main__":
    unittest.main()
