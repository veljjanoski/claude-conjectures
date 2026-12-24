"""Unit tests on hand-made sequences.

    python -I scripts/test_cc222.py
"""
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import alleles  # noqa: E402
import boundaries  # noqa: E402
import call_loci  # noqa: E402
import count_reads  # noqa: E402
import hairpin  # noqa: E402
import inserts  # noqa: E402
import split_scan  # noqa: E402
import summary  # noqa: E402

RNG = random.Random(222)
AMINO = "ACDEFGHIKLMNPQRSTVWY"
BACK = {}
for _codon, _aa in inserts.CODON.items():
    BACK.setdefault(_aa, []).append(_codon)


def random_dna(n, rng=RNG, at=0.7):
    return "".join(rng.choice("AT") if rng.random() < at else rng.choice("CG") for _ in range(n))


def random_protein(n, rng=RNG):
    return "M" + "".join(rng.choice(AMINO) for _ in range(n - 1))


def encode_protein(prot, rng=RNG):
    """DNA for a protein, with a stop codon at the end."""
    return "".join(rng.choice(BACK[a]) for a in prot) + "TAA"


def no_hairpins(dna):
    return not hairpin.find_hairpins(dna, min_stem=9, max_span=130)


def clean_dna(make):
    """Call make() until the result has no hairpin of its own."""
    for _ in range(1000):
        dna = make()
        if no_hairpins(dna):
            return dna
    raise RuntimeError("could not make hairpin-free DNA")


# A 48-letter insert: 12-pair G-C-rich stem, 24-letter loop.
STEM = "GCCGGATCCGGC"
INSERT48 = STEM + "TTAATATAAGTAATTTAGATAAAT" + hairpin.revcomp(STEM)
assert len(INSERT48) == 48


class HairpinTests(unittest.TestCase):
    def test_planted_hairpin_is_found_with_its_coordinates(self):
        left, right = clean_dna(lambda: random_dna(200)), clean_dna(lambda: random_dna(200))
        seq = left + "A" + INSERT48 + "A" + right
        found = [h for h in hairpin.find_hairpins(seq) if h[2] >= 12]
        self.assertEqual(found, [(201, 248, 12, sum(c in "GC" for c in STEM))])

    def test_stem_of_eight_is_not_reported(self):
        stem = "GCCGGATC"
        seq = "T" * 50 + "A" + stem + "TTTTATTT" + hairpin.revcomp(stem) + "C" + "T" * 50
        self.assertEqual(hairpin.find_hairpins(seq), [])

    def test_stem_of_nine_is_reported(self):
        stem = "GCCGGATCA"
        seq = "T" * 50 + "A" + stem + "TTTTATTT" + hairpin.revcomp(stem) + "C" + "T" * 50
        self.assertEqual([h[2] for h in hairpin.find_hairpins(seq)], [9])

    def test_mismatch_splits_the_stem(self):
        # 12 pairs with the 5th from the outside broken: 4 outside, 7 inside
        left_arm = "GCCGGATCCGGC"
        right_arm = list(hairpin.revcomp(left_arm))
        right_arm[-5] = "A" if right_arm[-5] != "A" else "C"
        seq = "T" * 40 + "A" + left_arm + "TTTTATTTT" + "".join(right_arm) + "C" + "T" * 40
        self.assertEqual(hairpin.find_hairpins(seq), [])

    def test_loop_has_at_least_three_letters(self):
        # a perfect palindrome of 24: pairs all the way in, so the stem is cut to leave a loop
        arm = "GCCGGATCAGTC"
        seq = "T" * 30 + "A" + arm + hairpin.revcomp(arm) + "C" + "T" * 30
        (a, b, stem, gc), = hairpin.find_hairpins(seq)
        self.assertEqual((a, b), (31, 54))
        self.assertEqual(stem, 10)                       # 24 letters, loop of 4

    def test_span_limit(self):
        stem = "GCCGGATCA"
        loop = ("AC" * 22)[:43]                           # span 9 + 43 + 9 = 61
        seq = "A" * 30 + "C" + stem + loop + hairpin.revcomp(stem) + "C" + "A" * 30
        self.assertEqual(hairpin.find_hairpins(seq, max_span=60), [])
        self.assertEqual(len(hairpin.find_hairpins(seq, max_span=61)), 1)

    def test_other_letters_pair_with_nothing(self):
        stem = "GCCGGATCA"
        seq = "T" * 30 + "A" + stem.replace("T", "N") + "TTTTATTT" + hairpin.revcomp(stem) + "C" + "T" * 30
        self.assertEqual(hairpin.find_hairpins(seq), [])

    def test_hairpin_at_the_very_ends_of_a_contig(self):
        stem = "GCCGGATCA"
        hp = stem + "TTTTATTT" + hairpin.revcomp(stem)
        self.assertEqual(hairpin.find_hairpins(hp), [(0, len(hp) - 1, 9, 6)])
        seq = hp + "T" * 100 + "A" + hp
        self.assertEqual(len(hairpin.find_hairpins(seq)), 2)

    def test_gc_pairs_are_counted(self):
        stem = "ATATATTAGC"                               # 2 G-C pairs of 10
        seq = "C" * 30 + "G" + stem + "CCCACCC" + hairpin.revcomp(stem) + "T" + "C" * 30
        (a, b, n, gc), = hairpin.find_hairpins(seq)
        self.assertEqual((n, gc), (10, 2))


class TranslationTests(unittest.TestCase):
    def test_translate(self):
        self.assertEqual(inserts.translate("ATGAAATAGGG"), "MK*")
        self.assertEqual(inserts.translate("ATGNNNTGA"), "MX*")

    def test_segments_map_back_to_the_dna(self):
        prot = random_protein(40)
        gene = encode_protein(prot)
        dna = "TA" + gene + "CCC"
        fwd = [(s, p) for strand, s, p in inserts.frame_segments(dna) if strand == 1 and prot in p]
        self.assertEqual(len(fwd), 1)
        s0, piece = fwd[0]
        self.assertEqual(s0 + 3 * piece.index(prot), 2)
        rc = hairpin.revcomp(dna)
        rev = [(s, p) for strand, s, p in inserts.frame_segments(rc) if strand == -1 and prot in p]
        self.assertEqual(len(rev), 1)
        s0, piece = rev[0]
        # on the reverse strand the first codon's first letter is at forward position s0 - 3*k
        first = s0 - 3 * piece.index(prot)
        self.assertEqual(hairpin.revcomp(rc[first - 2:first + 1]), gene[:3])

    def test_parse_tblastn(self):
        lines = ["g0001\t3\t45.1\t10\t40\t91\t183\n", "g0002\t3\t30.0\t5\t20\t200\t153\n",
                 "g0003\t4\t9.9\t1\t9\t1\t27\n"]
        hits = inserts.parse_tblastn(lines, min_bits=10)
        self.assertEqual(hits[0], inserts.Hit(3, "g0001", 45.1, 1, 10, 40, 90, 182))
        self.assertEqual(hits[1], inserts.Hit(3, "g0002", 30.0, -1, 5, 20, 152, 199))
        self.assertEqual(len(hits), 2)


class PairTests(unittest.TestCase):
    def test_forward_gene(self):
        # protein letters 1-50 end at contig 1149; letters 51-120 start at 1198: 48 extra letters
        L = inserts.Hit(0, "p", 50.0, 1, 1, 50, 400, 549)
        R = inserts.Hit(1, "p", 60.0, 1, 51, 120, 0, 209)
        (p,) = inserts.pair_hits([L], [R], 600, 1198)
        self.assertEqual((p.gap_dna, p.gap_aa, p.insert), (48, 0, 48))

    def test_hits_that_overlap_in_the_protein(self):
        # both hits claim protein letters 49-50: the formula takes them back out
        L = inserts.Hit(0, "p", 50.0, 1, 1, 50, 400, 549)
        R = inserts.Hit(1, "p", 60.0, 1, 49, 120, 0, 215)
        (p,) = inserts.pair_hits([L], [R], 600, 1192)
        self.assertEqual((p.gap_dna, p.gap_aa, p.insert), (42, -2, 48))

    def test_reverse_gene(self):
        L = inserts.Hit(0, "p", 50.0, -1, 51, 120, 300, 509)       # protein end is on the left
        R = inserts.Hit(1, "p", 60.0, -1, 1, 50, 0, 149)
        (p,) = inserts.pair_hits([L], [R], 0, 558)
        self.assertEqual((p.gap_dna, p.gap_aa, p.insert), (48, 0, 48))

    def test_wrong_order_or_strand_or_protein_gives_no_pair(self):
        L = inserts.Hit(0, "p", 50.0, 1, 60, 120, 400, 549)
        R = inserts.Hit(1, "p", 60.0, 1, 1, 50, 0, 149)
        self.assertEqual(inserts.pair_hits([L], [R], 600, 1198), [])
        self.assertEqual(inserts.pair_hits([L], [R._replace(strand=-1)], 600, 1198), [])
        self.assertEqual(inserts.pair_hits([L], [R._replace(prot="q")], 600, 1198), [])

    def test_qualifies(self):
        p = inserts.Pair("p", 1, 20.0, 20.0, 1, 50, 51, 120, 0, 49, 48, 0, 48)
        self.assertTrue(inserts.qualifies(p))
        self.assertFalse(inserts.qualifies(p._replace(bits_l=19.9)))
        self.assertFalse(inserts.qualifies(p._replace(insert=37)))
        self.assertFalse(inserts.qualifies(p._replace(insert=61)))


def scan_contigs(contigs, proteins, **cuts):
    """The pipeline of scan_genomes.py + call_loci.py on in-memory contigs."""
    hairpins = []
    for name, seq in contigs:
        cands = [h for h in hairpin.find_hairpins(seq, min_stem=9, max_span=60)]
        flank_seqs, offs = [], []
        for a, b, stem, gc in cands:
            left, lo, right, ro = inserts.flanks_of(seq, a, b)
            flank_seqs.extend((left, right))
            offs.append((lo, ro, len(left), len(right)))
        hits = inserts.search_phmmer(proteins, flank_seqs)
        by = {}
        for h in hits:
            by.setdefault(h.flank, []).append(h)
        for i, (a, b, stem, gc) in enumerate(cands):
            lo, ro, ll, rl = offs[i]
            pairs = [call_loci.PairRow(*p) for p in
                     inserts.pair_hits(by.get(2 * i, []), by.get(2 * i + 1, []), lo, ro)]
            hairpins.append(call_loci.Hairpin("test", name, len(seq), a, b, stem, gc, ll, rl,
                                              seq[a:b + 1], pairs))
    return call_loci.call(hairpins, **{**call_loci.MAIN, **cuts})


class EndToEndTests(unittest.TestCase):
    """Made-up genes in made-up DNA, searched with the real search tool."""

    @classmethod
    def setUpClass(cls):
        rng = random.Random(7)
        cls.rng = rng
        cls.proteins = [("pA", random_protein(160, rng)), ("pB", random_protein(140, rng)),
                        ("pC", random_protein(150, rng))]
        cls.genes = {n: clean_dna(lambda p=p: encode_protein(p, rng)) for n, p in cls.proteins}
        cls.spacer = staticmethod(lambda n: clean_dna(lambda: random_dna(n, rng)))

    def contig(self, *parts):
        return "".join(parts)

    def test_insert_in_a_gene_is_called_with_its_length(self):
        g = self.genes["pA"]
        cut = 3 * 60                                      # between codons 60 and 61
        seq = self.contig(self.spacer(700), g[:cut], INSERT48, g[cut:], self.spacer(700))
        (h, p), = scan_contigs([("c1", seq)], self.proteins)
        self.assertEqual((p.prot, p.strand, p.insert), ("pA", 1, 48))
        self.assertEqual(seq[h.a:h.b + 1], INSERT48)

    def test_insert_in_a_gene_on_the_other_strand(self):
        g = self.genes["pA"]
        cut = 3 * 60
        seq = hairpin.revcomp(self.contig(self.spacer(700), g[:cut], INSERT48, g[cut:], self.spacer(700)))
        (h, p), = scan_contigs([("c1", seq)], self.proteins)
        self.assertEqual((p.prot, p.strand, p.insert), ("pA", -1, 48))

    def test_insert_that_shifts_the_frame(self):
        g = self.genes["pA"]
        cut = 3 * 60 + 1                                  # inside a codon
        ins = INSERT48[:-1]                               # 47 letters: stem of 11, frame shifted
        seq = self.contig(self.spacer(700), g[:cut], "A", ins, g[cut:], self.spacer(700))
        found = scan_contigs([("c1", seq)], self.proteins)
        self.assertEqual(len(found), 1)
        self.assertIn(found[0][1].insert, (47, 48, 49, 50, 51))   # 48 extra letters, edges are fuzzy

    def test_hairpin_between_two_genes_is_not_called(self):
        seq = self.contig(self.spacer(300), self.genes["pA"], "TTAA", INSERT48, "TTAAT",
                          self.genes["pB"], self.spacer(300))
        self.assertEqual(scan_contigs([("c1", seq)], self.proteins), [])

    def test_gene_without_insert_is_not_called(self):
        seq = self.contig(self.spacer(700), self.genes["pA"], self.spacer(100), self.genes["pC"],
                          self.spacer(700))
        self.assertEqual(scan_contigs([("c1", seq)], self.proteins), [])

    def test_hairpin_made_of_coding_letters_is_not_called(self):
        # a hairpin that is part of the gene itself: nothing is extra
        prot = self.proteins[1][1]
        stem_aa = inserts.translate("GCCGGATCCGGC")       # AGSG
        loop_aa = prot[70:76]
        mid = "GCCGGATCCGGC" + "".join(BACK[a][0] for a in loop_aa) + hairpin.revcomp("GCCGGATCCGGC")
        new_prot = prot[:60] + inserts.translate(mid) + prot[60 + len(mid) // 3:]
        gene = clean_dna(lambda: encode_protein(prot[:60], self.rng)[:-3]) + mid + \
            clean_dna(lambda: encode_protein(prot[60 + len(mid) // 3:], self.rng))
        self.assertEqual(len(stem_aa), 4)
        seq = self.contig(self.spacer(700), gene, self.spacer(700))
        proteins = [("pB2", new_prot)]
        self.assertTrue(any(h[2] >= 12 for h in hairpin.find_hairpins(seq)))
        self.assertEqual(scan_contigs([("c1", seq)], proteins), [])

    def test_insert_at_a_contig_end_is_not_called(self):
        g = self.genes["pA"]
        cut = 3 * 60
        # the contig stops 9 letters after the insert: no room for a right-flank hit
        seq = self.contig(self.spacer(700), g[:cut], INSERT48, g[cut:cut + 9])
        self.assertEqual(scan_contigs([("c1", seq)], self.proteins), [])
        # and the same at the left end
        seq = self.contig(g[cut - 9:cut], INSERT48, g[cut:], self.spacer(700))
        self.assertEqual(scan_contigs([("c1", seq)], self.proteins), [])

    def test_insert_of_the_wrong_length_is_not_called(self):
        g = self.genes["pA"]
        cut = 3 * 60
        long_insert = STEM + clean_dna(lambda: random_dna(36, self.rng)) + hairpin.revcomp(STEM)
        self.assertEqual(len(long_insert), 60)
        seq = self.contig(self.spacer(700), g[:cut], "TTAAT", long_insert, g[cut:], self.spacer(700))
        self.assertEqual(scan_contigs([("c1", seq)], self.proteins), [])          # 65 extra letters
        self.assertEqual(len(scan_contigs([("c1", seq)], self.proteins, max_insert=70)), 1)

    def test_weak_stem_is_not_called_under_the_gc_cut(self):
        g = self.genes["pA"]
        cut = 3 * 60
        stem = "ATTATATTAGCA"                             # 3 G-C pairs of 12
        ins = stem + "CCCACCCACCCACCCACCCACCCC" + hairpin.revcomp(stem)
        seq = self.contig(self.spacer(700), g[:cut], ins, g[cut:], self.spacer(700))
        self.assertEqual(scan_contigs([("c1", seq)], self.proteins), [])
        self.assertEqual(len(scan_contigs([("c1", seq)], self.proteins, min_gc=0.0)), 1)

    def test_two_hairpins_in_one_insert_count_once(self):
        g = self.genes["pA"]
        cut = 3 * 60
        inner = "GGCCATGCA" + "TTTT" + hairpin.revcomp("GGCCATGCA")       # 22 letters, stem 9
        ins = "GCCGGATCCGGC" + "TA" + inner + "AT" + hairpin.revcomp("GCCGGATCCGGC")
        self.assertEqual(len(ins), 50)
        seq = self.contig(self.spacer(700), g[:cut], ins, g[cut:], self.spacer(700))
        self.assertGreaterEqual(len([h for h in hairpin.find_hairpins(seq) if h[2] >= 9]), 2)
        found = scan_contigs([("c1", seq)], self.proteins)
        self.assertEqual(len(found), 1)
        self.assertEqual(found[0][0].stem, 12)

    def test_two_inserts_in_one_gene_count_twice(self):
        g = self.genes["pA"]
        c1, c2 = 3 * 40, 3 * 110
        stem2 = "CGGCCTAGGCCG"
        ins2 = stem2 + "TTAATATAAGTAATTTAGATAAAT" + hairpin.revcomp(stem2)
        seq = self.contig(self.spacer(700), g[:c1], INSERT48, g[c1:c2], ins2, g[c2:], self.spacer(700))
        found = scan_contigs([("c1", seq)], self.proteins)
        self.assertEqual([p.insert for _, p in found], [48, 48])


def make_window(rng, insert_len=47, known=True):
    """A window dict as count_reads.load_windows makes it: 100 random letters,
    an insert, 100 random letters."""
    left, right = random_dna(100, rng, at=0.5), random_dna(100, rng, at=0.5)
    stem = "GGGCTAGTCCC"
    ins = ("TA" + stem + "AACTT" + hairpin.revcomp(stem) + random_dna(60, rng))[:insert_len]
    w = dict(locus="L1", seq=left + ins + right, known=known, gene_strand="+")
    w["class"], w["gene"] = "main", "g1"
    if known:
        w.update(x0=100, x1=100, D=insert_len)
    else:
        hs, he = 102, 102 + 2 * len(stem) + 5 - 1
        pad = count_reads.PAD
        w.update(x0=hs - pad, x1=hs - pad, D=he + pad + 1 - (hs - pad), hs=hs, he=he)
    return w, left, ins, right


class ReadTests(unittest.TestCase):
    def setUp(self):
        self.rng = random.Random(5)
        self.w, self.left, self.ins, self.right = make_window(self.rng)
        self.wins = [self.w]
        self.index = count_reads.build_index(self.wins)

    def classify(self, read):
        return count_reads.classify(read, self.wins, self.index)

    def test_read_with_insert_is_retained(self):
        c = self.classify(self.left[-45:] + self.ins + self.right[:50])
        self.assertEqual((c["kind"], c["left"], c["right"], c["mm_l"], c["mm_i"], c["mm_r"], c["middle"]),
                         ("retained", 45, 50, 0, 0, 0, 47))

    def test_read_without_insert_is_removed(self):
        c = self.classify(self.left[-60:] + self.right[:70])
        self.assertEqual((c["kind"], c["mm_l"], c["mm_r"], c["del_len"]), ("removed", 0, 0, 47))
        # a letter repeated by chance at the two edges can move the break by a letter or two
        # the letters over which the break can slide belong to neither flank
        self.assertEqual(c["left"] + c["right"] + c["middle"], 130)
        self.assertLessEqual(abs(c["left"] - 60), 2)

    def test_other_strand_reads(self):
        c = self.classify(hairpin.revcomp(self.left[-45:] + self.ins + self.right[:50]))
        self.assertEqual((c["kind"], c["orient"]), ("retained", "-"))
        c = self.classify(hairpin.revcomp(self.left[-60:] + self.right[:70]))
        self.assertEqual((c["kind"], c["orient"]), ("removed", "-"))

    def test_read_on_one_side_only_is_not_counted(self):
        self.assertIsNone(self.classify(self.left[-90:] + self.ins[:20]))
        self.assertIsNone(self.classify(self.left[-10:] + self.ins + self.right[:90]))

    def test_mismatches_are_counted_per_flank(self):
        read = list(self.left[-45:] + self.ins + self.right[:50])
        for i in (5, 20, 45 + 10, 45 + 47 + 30):
            read[i] = "A" if read[i] != "A" else "C"
        c = self.classify("".join(read))
        self.assertEqual((c["kind"], c["mm_l"], c["mm_i"], c["mm_r"]), ("retained", 2, 1, 1))

    def test_mismatches_in_a_short_flank_do_not_hide_a_read_without_the_insert(self):
        # two mismatches that leave no whole 12-letter word in a 30-letter flank:
        # the read must be found without the insert as easily as with it
        def spoil(read, places):
            read = list(read)
            for i in places:
                read[i] = "A" if read[i] != "A" else "C"
            return "".join(read)
        c = self.classify(spoil(self.left[-30:] + self.right[:90], (9, 19)))
        self.assertEqual((c["kind"], c["mm_l"], c["mm_r"], c["del_len"]), ("removed", 2, 0, 47))
        c = self.classify(spoil(self.left[-30:] + self.ins + self.right[:70], (9, 19)))
        self.assertEqual((c["kind"], c["mm_l"], c["mm_r"]), ("retained", 2, 0))
        c = self.classify(spoil(self.left[-90:] + self.right[:30], (90 + 9, 90 + 19)))
        self.assertEqual((c["kind"], c["mm_l"], c["mm_r"], c["del_len"]), ("removed", 0, 2, 47))

    def test_too_many_flank_mismatches_drop_the_read(self):
        read = list(self.left[-60:] + self.right[:70])
        for i in (3, 9, 15, 21):
            read[i] = "A" if read[i] != "A" else "C"
        self.assertIsNone(self.classify("".join(read)))

    def test_a_different_deletion_is_not_removed(self):
        # 30 letters missing instead of the 47-letter insert
        self.assertIsNone(self.classify(self.left[-60:] + self.ins[30:] + self.right[:70]))

    def test_unknown_edges_use_the_hairpin(self):
        w, left, ins, right = make_window(random.Random(6), known=False)
        index = count_reads.build_index([w])
        c = count_reads.classify(left[-50:] + ins + right[:50], [w], index)
        self.assertEqual(c["kind"], "retained")
        c = count_reads.classify(left[-50:] + right[:50], [w], index)
        self.assertEqual((c["kind"], c["del_len"]), ("removed", 47))
        # a deletion that leaves half of the hairpin is not "removed"
        self.assertIsNone(count_reads.classify(left[-50:] + ins[20:] + right[:50], [w], index))


class BoundaryTests(unittest.TestCase):
    def test_gap_is_placed_at_the_insert(self):
        rng = random.Random(7)
        left, right, ins = random_dna(80, rng, 0.5), random_dna(80, rng, 0.5), random_dna(47, rng, 0.5)
        xs, mism = boundaries.place_gap(left + ins + right, left + right, 47)
        self.assertEqual(mism, 0)
        self.assertIn(80, xs)
        self.assertLessEqual(xs[-1] - xs[0], 3)         # only chance repeats at the edges

    def test_repeated_edge_letters_give_a_range(self):
        rng = random.Random(8)
        left, right = random_dna(80, rng, 0.5), random_dna(80, rng, 0.5)
        body = random_dna(40, rng, 0.5)
        # the 45 extra letters can be "ACGTT" + body or body + "ACGTT", or anything between
        window = left + "ACGTT" + body + "ACGTT" + right
        xs, mism = boundaries.place_gap(window, left + "ACGTT" + right, 45)
        self.assertEqual(mism, 0)
        self.assertTrue(set(range(80, 86)) <= set(xs))

    def test_word_codes(self):
        seq = "ACGTACGTACGTACGTNACGTACGTACGTACGTA"
        codes = boundaries.codes_of(seq)
        self.assertEqual(int(codes[0]), boundaries.word_code(seq[:16]))
        self.assertEqual(int(codes[1]), -1)             # holds the N
        self.assertEqual(int(codes[17]), boundaries.word_code(seq[17:33]))


class SplitScanTests(unittest.TestCase):
    """The hairpin-free search: two hits to one protein with extra DNA between them."""

    def contig(self, insert):
        return "A" * 100 + "GCT" * 50 + insert + "GCT" * 50 + "A" * 100

    def hits(self, n, strand=1, total=None):
        a, b = (101, 250), (251 + n, 400 + n)
        if strand == -1:
            a, b = (total + 1 - a[0], total + 1 - a[1]), (total + 1 - b[0], total + 1 - b[1])
        return [("p", "c", 50.0, 1, 50) + a, ("p", "c", 40.0, 51, 100) + b]

    def test_insert_that_shifts_the_frame(self):
        seq = self.contig("C" * 47)
        (call,) = split_scan.calls_in(self.hits(47), {"c": seq})
        self.assertEqual(call[:5], ("c", "p", 1, 47, 0))
        self.assertEqual((call[7], call[8], call[9]), (250, 297, "shift"))
        self.assertEqual(seq[call[7]:call[8]], "C" * 47)

    def test_in_frame_insert_is_open_or_stop(self):
        (call,) = split_scan.calls_in(self.hits(48), {"c": self.contig("GCA" * 16)})
        self.assertEqual((call[3], call[9]), (48, "open"))
        (call,) = split_scan.calls_in(self.hits(48), {"c": self.contig("GCA" * 5 + "TAA" + "GCA" * 10)})
        self.assertEqual((call[3], call[9]), (48, "stop"))

    def test_gene_on_the_other_strand(self):
        seq = hairpin.revcomp(self.contig("GCA" * 5 + "TAA" + "GCA" * 10))
        (call,) = split_scan.calls_in(self.hits(48, -1, len(seq)), {"c": seq})
        self.assertEqual((call[2], call[3], call[9]), (-1, 48, "stop"))
        self.assertEqual(hairpin.revcomp(seq[call[7]:call[8]]), "GCA" * 5 + "TAA" + "GCA" * 10)

    def test_no_call_without_extra_dna_or_with_a_weak_or_distant_hit(self):
        seq = self.contig("")
        self.assertEqual(split_scan.calls_in(self.hits(0), {"c": seq}), [])
        seq = self.contig("C" * 47)
        weak = [h[:2] + (19.9,) + h[3:] if i else h for i, h in enumerate(self.hits(47))]
        self.assertEqual(split_scan.calls_in(weak, {"c": seq}), [])
        far = [h[:3] + (70, 100) + h[5:] if i else h for i, h in enumerate(self.hits(47))]
        self.assertEqual(split_scan.calls_in(far, {"c": seq}), [])
        wrong = [h[:5] + (h[6], h[5]) if i else h for i, h in enumerate(self.hits(47))]
        self.assertEqual(split_scan.calls_in(wrong, {"c": seq}), [])

    def test_every_pair_of_hits_is_written(self):
        # a third hit that pairs with the first one over a longer stretch: both pairs are kept
        seq = self.contig("C" * 47)
        hits = self.hits(47) + [("p", "c", 90.0, 51, 100, 298 + 52, 447 + 52)]
        calls = split_scan.calls_in(hits, {"c": seq})
        self.assertEqual(sorted(c[3] for c in calls), [47, 99])

    def test_stop_under_overlapping_hits_is_seen(self):
        # the two hits overlap by 2 amino acids; the stop lies in the overlap, outside the stretch between them
        seq = "A" * 100 + "GCT" * 48 + "TAAGCT" + "GCA" * 16 + "GCT" * 50 + "A" * 100
        hits = [("p", "c", 50.0, 1, 50, 101, 250), ("p", "c", 40.0, 49, 98, 251 + 42, 400 + 42)]
        (call,) = split_scan.calls_in(hits, {"c": seq})
        self.assertEqual((call[3], call[4], call[9]), (48, -2, "stop"))

    def test_hairpin_in_the_insert_is_reported(self):
        (call,) = split_scan.calls_in(self.hits(48), {"c": self.contig(INSERT48)})
        self.assertEqual(call[10], 12)
        (call,) = split_scan.calls_in(self.hits(47), {"c": self.contig("C" * 47)})
        self.assertEqual(call[10], 0)


class SummaryTests(unittest.TestCase):
    def pair(self, start, end, bits, main=0, gene="g1", strand="1"):
        return dict(genome="G", contig="c", gene=gene, strand=strand, between_start=str(start),
                    between_end=str(end), bits_first=str(bits), bits_second=str(bits), main_call=main)

    def test_pairs_over_the_same_stretch_count_once(self):
        # two pairs around one insert, in different 200-letter bins, and a third pair far away
        got = summary.places([self.pair(190, 240, 30), self.pair(205, 245, 50, main=1), self.pair(900, 950, 25)])
        self.assertEqual([(c["between_start"], c["bits_first"], c["main_call"]) for c in got],
                         [("205", "50", 1), ("900", "25", 0)])

    def test_pairs_of_other_genes_or_strands_stay_apart(self):
        got = summary.places([self.pair(190, 240, 30), self.pair(200, 240, 30, gene="g2"),
                              self.pair(200, 240, 30, strand="-1")])
        self.assertEqual(len(got), 3)

    def test_hairpin_must_fit_in_one_placement_of_the_insert(self):
        row = dict(edge_range="50-70", dna_insert="40", window_hairpin_start="52", window_hairpin_end="105")
        self.assertFalse(summary.hairpin_inside(row))       # 54 letters do not fit in 40 + 3 + 3
        row.update(window_hairpin_start="60", window_hairpin_end="95")
        self.assertTrue(summary.hairpin_inside(row))
        row = dict(edge_range="100-100", dna_insert="47", window_hairpin_start="97", window_hairpin_end="149")
        self.assertTrue(summary.hairpin_inside(row))        # sticks out by 3 at each end
        row.update(window_hairpin_end="150")
        self.assertFalse(summary.hairpin_inside(row))

    def test_longest_perfect_stem(self):
        self.assertEqual(summary.best_stem("ACGTGCAAAATTTTGCACGT"), (8, 4))
        self.assertEqual(summary.best_stem("AAAAAAAAAA"), (0, 0))


class AlleleTests(unittest.TestCase):
    def test_coding_span_of_a_whole_protein(self):
        # 10 amino acids at letters 101..130, either strand
        self.assertEqual(alleles.coding_span(1, 10, 101, 130, 10, 0, 10), (101, 130, 1))
        self.assertEqual(alleles.coding_span(1, 10, 130, 101, 10, 0, 10), (101, 130, -1))
        self.assertIsNone(alleles.coding_span(2, 10, 104, 130, 9, 0, 10))     # first amino acid not aligned
        self.assertIsNone(alleles.coding_span(1, 10, 101, 133, 11, 1, 10))    # a gap

    def test_coding_span_without_the_ends(self):
        # trim 2: amino acids 3..8 of 10; the alignment covers 2..9 at letters 104..127
        self.assertEqual(alleles.coding_span(2, 9, 104, 127, 8, 0, 10, 2), (107, 124, 1))
        self.assertEqual(alleles.coding_span(2, 9, 127, 104, 8, 0, 10, 2), (107, 124, -1))
        self.assertEqual(alleles.coding_span(1, 10, 101, 130, 10, 0, 10, 2), (107, 124, 1))
        self.assertIsNone(alleles.coding_span(4, 10, 110, 130, 7, 0, 10, 2))  # starts after amino acid 3
        self.assertIsNone(alleles.coding_span(1, 7, 101, 121, 7, 0, 10, 2))   # ends before amino acid 8

    def test_synonymous_share_of_one_codon(self):
        # GGA (G): all 3 changes of its last letter keep glycine; the other 6 do not
        self.assertAlmostEqual(alleles.synonymous_share(["GGA"]), 3 / 9)
        # ATG (M) has no synonymous change; a stop codon is skipped
        self.assertEqual(alleles.synonymous_share(["ATGTAA"]), 0.0)

    def test_stop_share_of_one_codon(self):
        # TGG (W): of its 9 one-letter changes, TGA and TAG are stops
        self.assertAlmostEqual(alleles.stop_share(["TGG"]), 2 / 9)
        # CTG (L): none of its 9 changes is a stop
        self.assertEqual(alleles.stop_share(["CTG"]), 0.0)

    def test_tree_joins_each_sequence_to_its_nearest(self):
        seqs = ["AAAAAAAAAAAA", "AAAAAAAAAAAC", "AAAAAAAACCCC", "AAAAAAAACCCG"]
        links = alleles.tree_links(seqs)
        self.assertEqual(len(links), 3)
        self.assertEqual(sorted(d for _, _, d in links), [1, 1, 3])

    def test_tree_of_one(self):
        self.assertEqual(alleles.tree_links(["ACG"]), [])


if __name__ == "__main__":
    unittest.main(verbosity=1)
