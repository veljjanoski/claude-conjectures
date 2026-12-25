"""Unit tests for the finders and the replacement rule. They need no downloaded data.

Usage:
    python -I test_cc231.py
"""
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gun4lib as g  # noqa: E402
import pairs as P  # noqa: E402
import rules as R  # noqa: E402
import summary as S  # noqa: E402


def rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def mutate(seq, positions):
    s = list(seq)
    for p in positions:
        s[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[p]]
    return "".join(s)


CODON = {"W": "TGG", "A": "GCT", "S": "TCT", "F": "TTT", "G": "GGT", "T": "ACT", "Q": "CAA",
         "M": "ATG", "K": "AAA", "L": "CTG", "*": "TAA", "E": "GAA", "V": "GTT", "Y": "TAT"}


def encode(protein):
    return "".join(CODON[a] for a in protein)


class Motif(unittest.TestCase):
    def test_exact_both_letters_and_strands(self):
        for w in "AT":
            m = g.MOTIF.replace("W", w)
            seq = rnd(50, 1) + m + rnd(50, 2)
            self.assertIn((50, "+", 0), g.find_motif(seq))
            self.assertIn((50, "-", 0), g.find_motif(g.revcomp(seq)))

    def test_mismatch_limit(self):
        m = g.MOTIF.replace("W", "A")
        two, three = mutate(m, [0, 9]), mutate(m, [0, 9, 15])
        self.assertEqual(g.find_motif("GG" + two + "GG"), [(2, "+", 2)])
        self.assertEqual(g.find_motif("GG" + three + "GG"), [])
        # the W position: C or G is a mismatch
        self.assertEqual(g.find_motif(g.MOTIF.replace("W", "C")), [(0, "+", 1)])

    def test_n_counts_as_mismatch_and_short_input(self):
        m = g.MOTIF.replace("W", "T")
        self.assertEqual(g.find_motif("N" + m[1:]), [(0, "+", 1)])
        self.assertEqual(g.find_motif("ACGT"), [])


class Translate(unittest.TestCase):
    def test_table(self):
        self.assertEqual(g.translate("ATGTGGTAAGCN"), "MW*X")
        self.assertEqual(g.translate("AATGTGG", 1), "MW")
        self.assertEqual(g.revcomp("AACGTN"), "NACGTT")


class Signature(unittest.TestCase):
    SIG = "WAAASAAAFGLSAQ"

    def test_found_on_both_strands_with_stop(self):
        gene = encode("M" + "A" * 20 + self.SIG + "A" * 10 + "*")
        seq = "CC" + gene + rnd(30, 3)
        for s, strand in ((seq, "+"), (g.revcomp(seq), "-")):
            hits = [h for h in g.find_signature(s) if h["sig_aa"] == self.SIG]
            self.assertEqual(len(hits), 1)
            h = hits[0]
            self.assertEqual(h["strand"], strand)
            self.assertEqual(h["sig_start"], 2 + 3 * 21)
            self.assertEqual(h["sig_end"], 2 + 3 * 35)
            self.assertEqual(h["stop"], 2 + 3 * 45)
            self.assertEqual(h["stop"] - h["sig_end"], 30)

    def test_stop_inside_does_not_match(self):
        broken = self.SIG[:2] + "*" + self.SIG[3:]
        self.assertEqual([h for h in g.find_signature(encode("M" + broken + "AA*"))
                          if h["strand"] == "+" and h["sig_start"] == 3], [])

    def test_no_stop_before_contig_end(self):
        hits = [h for h in g.find_signature(encode("M" + self.SIG + "AAA")) if h["strand"] == "+"]
        self.assertEqual(len(hits), 1)
        self.assertIsNone(hits[0]["stop"])

    def test_each_class_position(self):
        for bad in ("AAAASAAAFGLSAQ", "WAAAAAAAFGLSAQ", "WAAASAAAAGLSAQ", "WAAASAAAFALSAQ",
                    "WAAASAAAFGASAQ", "WAAASAAAFGLAAQ", "WAAASAAAFGLSAA"):
            self.assertEqual([h for h in g.find_signature(encode("M" + bad + "A*")) if h["strand"] == "+"
                              and h["sig_start"] == 3], [], bad)

    def test_two_matches_before_one_stop_are_one_gene_end(self):
        gene = encode("M" + self.SIG + "A" * 30 + self.SIG + "A" * 10 + "*")
        hits = [h for h in g.find_signature(gene) if h["strand"] == "+" and h["sig_start"] % 3 == 0]
        self.assertEqual(len(hits), 2)
        ends = g.gene_ends(hits)
        self.assertEqual(len(ends), 1)
        self.assertEqual(ends[0]["sig_start"], 3 * 45)
        self.assertEqual(ends[0]["n_signatures"], 2)
        # a frame that leaves the contig is kept as it is
        open_hits = [h for h in g.find_signature(encode("M" + self.SIG + "AAA")) if h["strand"] == "+"]
        self.assertEqual(len(g.gene_ends(open_hits)), 1)

    def test_tail(self):
        self.assertEqual(g.find_tail("GG" + "TCTCGC" + "GTCG" + "AGACTTGT" + "AA"), (2, 20, 0))
        self.assertEqual(g.find_tail("TCTTGC" + "AG" + "AGACTTGT"), (0, 16, 0))
        self.assertEqual(g.find_tail("TCTAGC" + "GTCG" + "AGACTTGA")[2], 2)
        self.assertIsNone(g.find_tail("ACGT"))
        self.assertTrue(R.has_tail(dict(tail=dict(mismatches=2))))
        self.assertFalse(R.has_tail(dict(tail=dict(mismatches=3))))
        self.assertFalse(R.has_tail(dict(tail=None)))

    def test_orfs(self):
        seq = encode("AAA*" + "M" + "A" * 40 + "*" + "AA")
        orfs = [o for o in g.orfs_six_frame(seq, 30) if o["strand"] == "+" and o["start"] % 3 == 0]
        self.assertEqual(len(orfs), 1)
        self.assertEqual((orfs[0]["start"], orfs[0]["end"]), (12, 12 + 3 * 41))
        self.assertFalse(orfs[0]["left_open"] or orfs[0]["right_open"])


class Compare(unittest.TestCase):
    def setUp(self):
        self.left, self.right = rnd(800, 10), rnd(900, 11)
        self.mid_a, self.mid_b = rnd(240, 12), rnd(240, 13)

    def build(self, mid_a, mid_b, left_b=None, right_b=None):
        a = self.left + mid_a + self.right
        b = (left_b or self.left) + mid_b + (right_b or self.right)
        anchors = (800, 800 + len(mid_a), 800, 800 + len(mid_b))
        return P.classify(P.compare(a, b), anchors), P.compare(a, b)

    def test_edit_distance_and_local_score(self):
        self.assertEqual(P.edit_distance("ACGTACGT", "ACGTACGT"), 0)
        self.assertEqual(P.edit_distance("ACGTACGT", "ACGAACGT"), 1)
        self.assertEqual(P.edit_distance("ACGTACGT", "ACGACGT"), 1)
        self.assertEqual(P.edit_distance("", "ACG"), 3)
        self.assertEqual(P.local_score("TTTTACGTACGTTTTT", "GGGGACGTACGTGGGG"), 8)
        self.assertEqual(P.local_score("AAAA", "CCCC"), 0)

    def test_identical(self):
        c, rec = self.build(self.mid_a, self.mid_a)
        self.assertEqual(rec["events"], [])
        self.assertTrue(c["comparable"])
        self.assertFalse(c["replacement"])

    def test_replacement_of_whole_segment(self):
        seg_a, seg_b = rnd(40, 20), rnd(55, 21)
        c, _ = self.build(self.mid_a[:150] + seg_a + self.mid_a[190:], self.mid_a[:150] + seg_b + self.mid_a[190:])
        self.assertTrue(c["replacement"])
        self.assertLessEqual(abs(c["best"][0] - 950), 3)       # chance matches at the edges
        self.assertGreaterEqual(min(c["best"][1], c["best"][3]), 36)

    def test_eleven_letters_is_too_short(self):
        seg_a, seg_b = "ACACACACACA", "GTGTGTGTGTG"
        c, _ = self.build(self.mid_a[:150] + seg_a + self.mid_a[161:], self.mid_a[:150] + seg_b + self.mid_a[161:])
        self.assertTrue(c["comparable"])
        self.assertFalse(c["replacement"])
        seg_a, seg_b = "ACACACACACAC", "GTGTGTGTGTGT"
        c, _ = self.build(self.mid_a[:150] + seg_a + self.mid_a[162:], self.mid_a[:150] + seg_b + self.mid_a[162:])
        self.assertTrue(c["replacement"])

    def test_insertion_is_not_a_replacement(self):
        c, _ = self.build(self.mid_a, self.mid_a[:150] + rnd(60, 22) + self.mid_a[150:])
        self.assertTrue(c["comparable"])
        self.assertFalse(c["replacement"])

    def test_scattered_single_letter_changes_are_not_a_replacement(self):
        c, rec = self.build(self.mid_a, mutate(self.mid_a, [100, 104, 108, 160]))
        self.assertTrue(c["comparable"])
        self.assertFalse(c["replacement"])
        self.assertEqual(c["middle_diff"], 4)
        self.assertEqual([e[1] for e in rec["events"]], [1, 1, 1, 1])

    def test_diverged_but_related_stretch_is_not_a_replacement(self):
        # 60 letters, every sixth changed: 83% identical
        c, _ = self.build(self.mid_a, mutate(self.mid_a, range(100, 160, 6)))
        self.assertTrue(c["comparable"])
        self.assertFalse(c["replacement"])

    def test_three_differences_in_a_flank(self):
        seg_a, seg_b = rnd(40, 20), rnd(55, 21)
        mid_a, mid_b = self.mid_a[:150] + seg_a + self.mid_a[190:], self.mid_a[:150] + seg_b + self.mid_a[190:]
        c, _ = self.build(mid_a, mid_b, left_b=mutate(self.left, [500, 600]))
        self.assertTrue(c["replacement"])                      # two are allowed
        c, _ = self.build(mid_a, mid_b, left_b=mutate(self.left, [500, 600, 700]))
        self.assertFalse(c["replacement"])
        self.assertFalse(c["comparable"])
        c, _ = self.build(mid_a, mid_b, right_b=mutate(self.right, [100, 200, 300]))
        self.assertFalse(c["replacement"])
        # differences farther than 600 letters from the stretch do not count
        c, _ = self.build(mid_a, mid_b, left_b=mutate(self.left, [50, 100, 150, 700]))
        self.assertTrue(c["replacement"])

    def test_flank_cut_by_contig_end(self):
        seg_a, seg_b = rnd(40, 20), rnd(55, 21)
        a = self.left + self.mid_a[:150] + seg_a + self.mid_a[190:] + self.right[:300]
        b = self.left + self.mid_a[:150] + seg_b + self.mid_a[190:] + self.right
        c = P.classify(P.compare(a, b), (800, 1040, 800, 1055))
        self.assertFalse(c["replacement"])
        self.assertFalse(c["comparable"])

    def test_stretch_outside_the_gene_end_is_not_counted(self):
        right_b = self.right[:100] + rnd(40, 30) + self.right[140:]
        c, _ = self.build(self.mid_a, self.mid_a, right_b=right_b)
        self.assertFalse(c["replacement"])
        left_b = self.left[:700] + rnd(40, 31) + self.left[740:]
        c, _ = self.build(self.mid_a, self.mid_a, left_b=left_b)
        self.assertFalse(c["replacement"])

    def test_stretch_across_the_stop_codon_is_counted(self):
        a = self.left + self.mid_a + self.right
        b = self.left + self.mid_a[:220] + rnd(50, 32) + self.right[20:]
        c = P.classify(P.compare(a, b), (800, 1040, 800, 1050))
        self.assertTrue(c["replacement"])

    def test_order_does_not_matter(self):
        seg_a, seg_b = rnd(40, 20), rnd(55, 21)
        a = self.left + self.mid_a[:150] + seg_a + self.mid_a[190:] + self.right
        b = mutate(self.left, [400]) + self.mid_a[:150] + seg_b + self.mid_a[190:] + mutate(self.right, [10, 20])
        c1 = P.classify(P.compare(a, b), (800, 1040, 800, 1055))
        c2 = P.classify(P.compare(b, a), (800, 1055, 800, 1040))
        self.assertEqual(c1["replacement"], c2["replacement"])
        self.assertEqual((c1["best"][6], c1["best"][7]), (c2["best"][6], c2["best"][7]))
        self.assertEqual((c1["best"][6], c1["best"][7]), (1, 2))

    def test_three_letter_insertion_beside_the_stretch(self):
        # a codon inserted 30 letters before the replaced stretch: 3 differences in its left flank
        mid_a = self.mid_a[:150] + rnd(40, 20) + self.mid_a[190:]
        mid_b = self.mid_a[:120] + "ACG" + self.mid_a[120:150] + rnd(55, 21) + self.mid_a[190:]
        a, b = self.left + mid_a + self.right, self.left + mid_b + self.right
        rec, anchors = P.compare(a, b), (800, 800 + len(mid_a), 800, 800 + len(mid_b))
        c = P.classify(rec, anchors)
        self.assertFalse(c["replacement"])
        self.assertTrue(c["anchor_ok"])                       # the flanks around the gene end are clean
        self.assertIsNotNone(c["best_any"])
        self.assertTrue(P.classify(rec, anchors, indel_as_one=True)["replacement"])

    def test_assembly_gap_is_not_a_candidate(self):
        c, _ = self.build(self.mid_a, self.mid_a[:150] + "N" * 40 + self.mid_a[190:])
        self.assertTrue(c["comparable"])
        self.assertFalse(c["replacement"])

    def test_inversion_is_called_but_flagged(self):
        seg = rnd(60, 50)
        c, _ = self.build(self.mid_a[:150] + seg + self.mid_a[150:], self.mid_a[:150] + g.revcomp(seg) + self.mid_a[150:])
        self.assertTrue(c["replacement"])
        self.assertGreaterEqual(c["best"][8], 0.5 * min(c["best"][1], c["best"][3]))
        c, _ = self.build(self.mid_a[:150] + seg + self.mid_a[150:], self.mid_a[:150] + rnd(60, 51) + self.mid_a[150:])
        self.assertLess(c["best"][8], 0.5 * min(c["best"][1], c["best"][3]))

    def test_unrelated_sequences(self):
        self.assertFalse(P.classify(P.compare(rnd(1900, 40), rnd(1900, 41)), (800, 1040, 800, 1040))["comparable"])
        self.assertFalse(P.classify(None, (800, 1040, 800, 1040))["comparable"])


def y1(strand="-", score=65.0, hmm=(5, 120), orf_start=80, start=True, left_open=False, right_open=False):
    return dict(strand=strand, score=score, hmm_from=hmm[0], hmm_to=hmm[1], orf_start=orf_start,
                orf_end=orf_start + 800, start_before=start, left_open=left_open, right_open=right_open)


class Rules(unittest.TestCase):
    def test_y1_state(self):
        self.assertEqual(R.y1_state(dict(y1=[])), "none")
        self.assertEqual(R.y1_state(dict(y1=[y1()])), "intact")
        self.assertEqual(R.y1_state(dict(y1=[y1(hmm=(5, 61), score=40.0)])), "remnant")
        self.assertEqual(R.y1_state(dict(y1=[y1(strand="+")])), "remnant")
        self.assertEqual(R.y1_state(dict(y1=[y1(start=False)])), "remnant")
        self.assertEqual(R.y1_state(dict(y1=[y1(orf_start=700)])), "remnant")
        self.assertEqual(R.y1_state(dict(y1=[y1(orf_start=1500)])), "none")
        self.assertEqual(R.y1_state(dict(y1=[y1(score=12.0, hmm=(5, 40))])), "none")
        self.assertEqual(R.y1_state(dict(y1=[y1(left_open=True)])), "cut")
        self.assertEqual(R.y1_state(dict(y1=[y1(hmm=(5, 61), score=40.0), y1()])), "intact")
        self.assertEqual(R.y1_state(dict(y1=[y1(orf_start=700)]), max_dist=1000), "intact")

    def test_motif_and_gun4(self):
        locus = dict(motifs=[dict(offset=70, strand="+", mismatches=2)])
        self.assertTrue(R.has_motif(locus))
        self.assertFalse(R.has_motif(locus, max_mismatch=1))
        self.assertFalse(R.has_motif(dict(motifs=[dict(offset=900, strand="+", mismatches=0)])))
        self.assertTrue(R.is_gun4(dict(stop=10, gun4_score=30.0)))
        self.assertFalse(R.is_gun4(dict(stop=10, gun4_score=None)))
        self.assertTrue(R.is_gun4(dict(stop=10, gun4_score=None), need_profile=False))
        self.assertFalse(R.is_gun4(dict(stop=None, gun4_score=99.0)))

    def test_pair_class(self):
        self.assertEqual(R.pair_class("intact", True, "none", False), "intact")
        self.assertEqual(R.pair_class("remnant", True, "cut", False), "cut")
        self.assertEqual(R.pair_class("none", False, "remnant", False), "remnant")
        self.assertEqual(R.pair_class("none", False, "none", True), "motif")
        self.assertEqual(R.pair_class("none", False, "none", False), "none")


def locus(acc, n, hap, y1_hits=(), motifs=(), tail=None, species="s__X y"):
    return dict(kind="gun4", accession=acc, locus=n, species=species, hap=hap, stop=1040, sig_end=800,
                gun4_score=100.0, y1=list(y1_hits), motifs=list(motifs), tail=tail, contig="c", strand="+",
                sig_contig_pos=758, sig_aa="W", hap_sig=800, hap_after=1043, hap_len=1943,
                left_avail=1000, right_avail=2000, _isolate=True)


class Summary(unittest.TestCase):
    def setUp(self):
        left, right, mid = rnd(800, 10), rnd(900, 11), rnd(243, 12)
        self.h0 = left + mid + right
        self.h1 = left + mid[:150] + rnd(50, 20) + mid[190:] + right      # replaced stretch, 10 longer
        self.h2 = left + mutate(mid, [100]) + right                       # one letter changed

    def pair(self, a, b, sa, sb, after_b=1043):
        return dict(species="s__X y", kind="gun4", a=a, b=b, anchors=[800, 1043, 800, after_b],
                    rec=P.compare(sa, sb))

    def test_fisher_matches_the_page(self):
        self.assertAlmostEqual(S.fisher(8, 40, 1, 559)[0] / 7.2e-9, 1, places=1)
        self.assertAlmostEqual(S.fisher(8, 40, 3, 557)[0] / 1.2e-7, 1, places=1)
        self.assertAlmostEqual(S.fisher(8, 40, 0, 114)[0] / 3.8e-5, 1, places=1)
        self.assertAlmostEqual(S.fisher(3, 1, 1, 3)[0], 34 / 70)
        self.assertAlmostEqual(S.fisher(3, 1, 1, 3)[1], 17 / 70)
        self.assertEqual(S.fisher(0, 5, 0, 5), (1.0, 1.0))

    def test_identical_haplotype_in_two_genomes_is_a_comparable_pair(self):
        loci = [locus("G1", 0, 0), locus("G2", 0, 0), locus("G3", 0, 1)]
        table, calls, _ = S.evaluate(loci, [], {})
        self.assertEqual(table["none"]["s__X y"]["pairs"], 1)
        self.assertEqual(calls, [])
        table, _, _ = S.evaluate(loci, [], dict(distinct_only=True))
        self.assertEqual(len(table["none"]), 0)

    def test_replacement_between_two_genomes_and_classes(self):
        intact = [y1()]
        loci = [locus("G1", 0, 0, y1_hits=intact), locus("G2", 0, 1, y1_hits=intact), locus("G3", 0, 2)]
        prs = [self.pair(0, 1, self.h0, self.h1, 1053), self.pair(0, 2, self.h0, self.h2)]
        table, calls, _ = S.evaluate(loci, prs, {})
        self.assertEqual(table["intact"]["s__X y"]["pairs"], 2)        # G1-G2 and G1-G3 (one member intact)
        self.assertEqual(table["intact"]["s__X y"]["repl"], 1)
        self.assertEqual(len(calls), 1)
        self.assertEqual((calls[0]["genome_a"], calls[0]["genome_b"]), ("G1", "G2"))
        table, _, _ = S.evaluate(loci, prs, dict(same_state=True))
        self.assertEqual(table["intact"]["s__X y"]["pairs"], 1)

    def test_two_loci_of_one_genome_are_never_a_pair_and_get_flagged(self):
        loci = [locus("G1", 0, 0), locus("G1", 1, 1), locus("G2", 0, 1)]
        prs = [self.pair(0, 1, self.h0, self.h1, 1053)]
        table, calls, _ = S.evaluate(loci, prs, {})
        self.assertEqual(table["none"]["s__X y"]["pairs"], 2)          # G1(0)-G2 replaced, G1(1)-G2 identical
        self.assertEqual(table["none"]["s__X y"]["repl"], 1)
        self.assertEqual(calls[0]["second_copy"], 1)
        table, calls, _ = S.evaluate(loci, prs, dict(no_second_copy=True))
        self.assertEqual(len(table["none"]), 0)

    def test_tail_subclass_and_exclusive_classes(self):
        tail = dict(mismatches=0)
        loci = [locus("G1", 0, 0, tail=tail), locus("G2", 0, 1, tail=tail),
                locus("G1", 1, 2, y1_hits=[y1()]), locus("G2", 1, 2, y1_hits=[y1()])]
        prs = [self.pair(0, 1, self.h0, self.h2)]
        table, _, _ = S.evaluate(loci, prs, {})
        self.assertEqual(table["none+tail"]["s__X y"]["pairs"], 1)
        self.assertEqual(table["none"]["s__X y"]["pairs"], 1)
        self.assertEqual(table["intact"]["s__X y"]["pairs"], 1)
        table, _, _ = S.evaluate(loci, prs, dict(exclusive=True))
        self.assertEqual((len(table["intact"]), len(table["none"]), len(table["none+tail"])), (1, 0, 0))


if __name__ == "__main__":
    unittest.main()
