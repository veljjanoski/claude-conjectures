"""Unit tests on hand-made sequences.  Run:  python -I scripts/test_cc228.py"""
import os
import random
import sys
import unittest
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ssr  # noqa: E402
import genedef  # noqa: E402
import collect  # noqa: E402
import scan_genomes  # noqa: E402
import census_stream  # noqa: E402
import strains  # noqa: E402

# A background with no repeat of its own (checked in setUpClass).
BG = ("ACGTCATGACTGATCGTAGCATCGACTAGCTAGTCAGTCGATACGTACTGCATGCATCGTAGTCAGCTAGCATCGATGCTAGTC"
      "GATCATGCAGTCAGTACGTCAGTACGATGCTAGCTGACTGATGCATGCAGTCGATGCATCGTACGTAGCTAGTACGATCGTACT")


def brute_repeats(seq, min_len, min_unit, max_unit, min_copies=2):
    """Slow reference: try every start and period, keep maximal primitive runs."""
    out = set()
    n = len(seq)
    for p in range(min_unit, max_unit + 1):
        i = 0
        while i + p < n:
            if seq[i] != seq[i + p] or seq[i] == "N":
                i += 1
                continue
            j = i
            while j + p < n and seq[j] == seq[j + p] and seq[j] != "N":
                j += 1
            length = j - i + p
            unit = seq[i:i + p]
            if length >= max(min_len, min_copies * p) and ssr.is_primitive(unit):
                out.add((i, j + p, p, unit))
            i = j + 1
    return sorted(out)


class Repeats(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        assert ssr.find_repeats(BG[:90], min_len=12) == [], "only BG[:90] is used"

    def test_plain_repeat_both_strands(self):
        left, right = BG[:40], BG[40:90]
        seq = left + "AAG" * 8 + right
        reps = ssr.find_repeats(seq, min_len=20)
        self.assertEqual(len(reps), 1)
        s, e, p, unit = reps[0]
        self.assertEqual(p, 3)
        self.assertEqual(ssr.canonical(unit), ("AAG", "+"))
        self.assertGreaterEqual(e - s, 24)
        rc = ssr.revcomp(seq)
        reps2 = ssr.find_repeats(rc, min_len=20)
        self.assertEqual(len(reps2), 1)
        s2, e2, p2, unit2 = reps2[0]
        self.assertEqual((s2, e2), (len(seq) - e, len(seq) - s))
        self.assertEqual(ssr.canonical(unit2), ("AAG", "-"))

    def test_rotations_share_a_class(self):
        for u in ("AAG", "AGA", "GAA"):
            self.assertEqual(ssr.canonical(u), ("AAG", "+"))
        for u in ("CTT", "TCT", "TTC"):
            self.assertEqual(ssr.canonical(u), ("AAG", "-"))
        for u in ("AAGC", "AGCA", "GCAA", "CAAG"):
            self.assertEqual(ssr.canonical(u), ("AAGC", "+"))
        for u in ("GCTT", "CTTG", "TTGC", "TGCT"):
            self.assertEqual(ssr.canonical(u), ("AAGC", "-"))
        self.assertEqual(ssr.canonical("AT"), ("AT", "b"))
        self.assertEqual(ssr.canonical("ACGT"), ("ACGT", "b"))

    def test_aagc_is_not_an_aag_repeat(self):
        seq = "CTGAC" + "AAGC" * 6 + "TTGAC"
        reps = ssr.find_repeats(seq, min_len=15)
        self.assertEqual([(p, ssr.canonical(u)[0]) for _, _, p, u in reps], [(4, "AAGC")])
        seq = "CTGAC" + "AAG" * 7 + "TCGAC"
        reps = ssr.find_repeats(seq, min_len=15)
        self.assertEqual([(p, ssr.canonical(u)[0]) for _, _, p, u in reps], [(3, "AAG")])

    def test_adjacent_aag_and_aagc_runs_are_both_found(self):
        seq = "CTGTC" + "AAG" * 7 + "CAAGC" + "AAGC" * 5 + "TTGAC"
        classes = sorted(ssr.canonical(u)[0] for _, _, _, u in ssr.find_repeats(seq, min_len=15))
        self.assertEqual(classes, ["AAG", "AAGC"])

    def test_length_threshold(self):
        # 19 letters of AAG: below 20, at or above 15
        seq = "C" + ("AAG" * 7)[:19] + "T"
        self.assertEqual(ssr.find_repeats(seq, min_len=20), [])
        self.assertEqual(len(ssr.find_repeats(seq, min_len=15)), 1)
        seq = "C" + ("AAG" * 7)[:20] + "T"
        (s, e, p, u), = ssr.find_repeats(seq, min_len=20)
        self.assertEqual((s, e, e - s), (1, 21, 20))

    def test_two_full_units_needed(self):
        unit = "ACGTTGCAGTCA"                       # 12 letters
        seq = "T" + (unit * 2)[:20] + "G"           # 20 letters but under two units
        self.assertEqual(ssr.find_repeats(seq, min_len=20), [])
        seq = "T" + unit * 2 + "G"
        self.assertEqual([(e - s, p) for s, e, p, _ in ssr.find_repeats(seq, min_len=20)], [(24, 12)])

    def test_homopolymer_and_non_primitive_units_skipped(self):
        self.assertEqual(ssr.find_repeats("C" + "A" * 40 + "G", min_len=15), [])
        reps = ssr.find_repeats("G" + "AC" * 15 + "T", min_len=15)
        self.assertEqual([(p, u) for _, _, p, u in reps], [(2, "AC")])

    def test_contig_ends(self):
        seq = "AAG" * 8
        self.assertEqual(ssr.find_repeats(seq, min_len=20), [(0, 24, 3, "AAG")])
        flank5, run = ssr.oriented(seq, 0, 24, "+")
        self.assertEqual((flank5, run), ("", seq))
        self.assertEqual(ssr.half_sites(flank5, run), [])
        seq2 = "TG" + "CTT" * 8                     # reverse strand, site would be past the end
        (s, e, p, u), = ssr.find_repeats(seq2, min_len=20)
        flank5, run = ssr.oriented(seq2, s, e, ssr.canonical(u)[1])
        self.assertEqual(flank5, "")
        self.assertEqual(ssr.half_sites(flank5, run), [])

    def test_n_breaks_a_repeat(self):
        seq = "C" + "AAG" * 4 + "N" + "AAG" * 4 + "T"
        self.assertEqual(ssr.find_repeats(seq, min_len=15), [])
        seq = "CNNNNNNNNNNNNNNNNNNNNNNNNNNT"
        self.assertEqual(ssr.find_repeats(seq, min_len=15), [])

    def test_matches_brute_force_on_random_sequences(self):
        rng = random.Random(1)
        for trial in range(300):
            alphabet = rng.choice(["AC", "ACG", "ACGT", "AGN", "ACGTN"])
            seq = "".join(rng.choice(alphabet) for _ in range(rng.randint(1, 120)))
            min_len = rng.choice([6, 8, 15, 20])
            self.assertEqual(ssr.find_repeats(seq, min_len=min_len),
                             brute_repeats(seq, min_len, 2, 12), (seq, min_len))


class HalfSite(unittest.TestCase):
    def sites(self, seq):
        reps = [r for r in ssr.find_repeats(seq, min_len=20)]
        self.assertEqual(len(reps), 1, reps)
        s, e, p, u = reps[0]
        flank5, run = ssr.oriented(seq, s, e, ssr.canonical(u)[1])
        return ssr.half_sites(flank5, run)

    def test_gap_zero_one_and_three(self):
        left = BG[:50]
        self.assertEqual(self.sites(left + "TTGC" + "AGA" * 8 + "CCTCA"), [(0, "TTGC", False)])
        self.assertEqual(self.sites(left + "TTGCG" + "GAA" * 8 + "TCTCA"), [(1, "TTGC", False)])
        self.assertEqual(self.sites(left + "TTGCCTC" + "GAA" * 8 + "TCTCA"), [(3, "TTGC", False)])

    def test_site_whose_end_belongs_to_the_repeat(self):
        # TTGC + AAGCAAGC...: the letters GC also continue the repeat (GCAA
        # GCAA ...), so the run starts two letters earlier and the site
        # overlaps it by two (gap -2): outside the main 0-3 window, inside the
        # "-2 to 3" variant. TTGC + GCAAGCAA... is the gap-0 form.
        sites = self.sites(BG[:50] + "TTGC" + "AAGC" * 6 + "TTCA")
        self.assertEqual(sites, [(-2, "TTGC", False)])
        self.assertFalse(ssr.has_site(sites, 0, 3))
        self.assertTrue(ssr.has_site(sites, -2, 3))
        self.assertEqual(self.sites(BG[:50] + "TTGC" + "GCAA" * 6 + "TTCA")[0][0], 0)

    def test_no_site(self):
        self.assertEqual(self.sites(BG[:50] + "CTGCT" + "GAA" * 8 + "TCTCA"), [])

    def test_site_too_far_is_outside_the_main_window(self):
        sites = self.sites(BG[:50] + "TTGCCTCC" + "GAA" * 8 + "TCTCA")
        self.assertEqual(sites, [(4, "TTGC", False)])
        self.assertFalse(ssr.has_site(sites, 0, 3))
        self.assertTrue(ssr.has_site(sites, 0, 4))

    def test_overlapping_site(self):
        # TT + GAA GAA ...: TTGA overlaps the run by two letters
        sites = self.sites(BG[:50] + "CTT" + "GAA" * 8 + "TCTCA")
        self.assertEqual(sites, [(-2, "TTGA", False)])
        self.assertFalse(ssr.has_site(sites, 0, 3))
        self.assertTrue(ssr.has_site(sites, -2, 3))

    def test_reverse_strand(self):
        fwd = BG[:50] + "TTGCG" + "GAA" * 8 + "TCTCA" + BG[60:90]
        self.assertEqual(self.sites(ssr.revcomp(fwd)), [(1, "TTGC", False)])

    def test_site_on_the_wrong_side_does_not_count(self):
        # half-site after the run, or its reverse complement before it
        self.assertEqual(self.sites(BG[:50] + "CACTC" + "GAA" * 8 + "TTTGCAT" + BG[60:90]), [])
        self.assertEqual(self.sites(BG[:50] + "GCAAC" + "GAA" * 8 + "TCTCA" + BG[60:90]), [])

    def test_aagc_repeat_does_not_score_its_own_units(self):
        # (GCTT)n contains TTGC inside the run on the other strand; only the
        # 5' flank in the AAGC reading counts
        self.assertEqual(self.sites(BG[:50] + "CACTC" + "GCAA" * 6 + "TCTCA" + BG[60:90]), [])
        self.assertEqual(self.sites(BG[:50] + "CATTGC" + "GCAA" * 6 + "TCTCA" + BG[60:90]),
                         [(0, "TTGC", False)])

    def test_gg_upstream(self):
        seq = BG[:40] + "GG" + "ACTCATCA" + "TTGC" + "AGA" * 8 + "CCTCA"
        self.assertEqual(self.sites(seq), [(0, "TTGC", True)])
        seq = BG[:40] + "GA" + "ACTCATCA" + "TTGC" + "AGA" * 8 + "CCTCA"
        self.assertEqual(self.sites(seq), [(0, "TTGC", False)])

    def test_encode_decode(self):
        sites = [(0, "TTGC", True), (-2, "TTGA", False)]
        self.assertEqual(ssr.decode_sites(ssr.encode_sites(sites)), sites)
        self.assertEqual(ssr.decode_sites(ssr.encode_sites([])), [])


class Shuffles(unittest.TestCase):
    def test_dinuc_shuffle_keeps_pairs(self):
        rng = random.Random(2)
        for trial in range(200):
            seq = "".join(rng.choice("ACGT") for _ in range(rng.randint(3, 80)))
            new = ssr.shuffle_dinuc(seq, rng)
            self.assertEqual(Counter(zip(seq, seq[1:])), Counter(zip(new, new[1:])))
            self.assertEqual((seq[0], seq[-1], len(seq)), (new[0], new[-1], len(new)))

    def test_dinuc_shuffle_changes_the_sequence(self):
        rng = random.Random(3)
        seq = BG[:60]
        self.assertGreater(len({ssr.shuffle_dinuc(seq, rng) for _ in range(50)}), 40)

    def test_mono_shuffle_keeps_letters(self):
        rng = random.Random(4)
        new = ssr.shuffle_mono(BG[:60], rng)
        self.assertEqual(Counter(new), Counter(BG[:60]))

    def test_shuffled_rate_is_near_chance(self):
        # equal letter frequencies, gap 0 only: chance is 2/256 per shuffle
        rng = random.Random(5)
        flank = "".join(rng.choice("ACGT") for _ in range(4000))
        hits = 0
        n = 4000
        for i in range(n):
            f = ssr.shuffle_mono(flank[i % 3000:i % 3000 + 50], rng)
            hits += ssr.has_site(ssr.half_sites(f, "AGAAGAAGAAGAAGAAGAAGA"), 0, 0)
        self.assertLess(abs(hits / n - 2 / 256), 0.006)

    def test_shuffled_rate_keeps_the_run(self):
        rng = random.Random(6)
        # flank is all C except a final TT: with the run starting GAA, every
        # dinucleotide shuffle keeps the last letter T, never both T's in place
        rate = ssr.shuffled_site_rate("C" * 48 + "AC", "GAAGAAGAAGAAGAAGAAGAA", 50, rng, -2, 3)
        self.assertEqual(rate, 0.0)
        self.assertIsNone(ssr.shuffled_site_rate("ACNT" * 20, "GAAGAAGAAGAAGAAGAAGAA", 5, rng))


class Codons(unittest.TestCase):
    def test_translate(self):
        self.assertEqual(ssr.translate("ATGGCTGAAGAATAA"), "MAEE*")

    def test_synonymous_shuffle_keeps_protein_and_codon_counts(self):
        rng = random.Random(7)
        codons = [c for c in ssr.CODON_TABLE if ssr.CODON_TABLE[c] != "*"]
        for trial in range(50):
            cds = "ATG" + "".join(rng.choice(codons) for _ in range(120)) + "TAA"
            keep = set(range(40, 50))
            new = ssr.shuffle_synonymous(cds, keep, rng)
            self.assertEqual(ssr.translate(new), ssr.translate(cds))
            self.assertEqual(Counter(new[i:i + 3] for i in range(0, len(new), 3)),
                             Counter(cds[i:i + 3] for i in range(0, len(cds), 3)))
            self.assertEqual(new[120:150], cds[120:150])
            self.assertEqual(new[:3], "ATG")
            self.assertNotEqual(new, cds)


class KnownAnswer(unittest.TestCase):
    def test_planted_sites_are_counted_exactly(self):
        rng = random.Random(8)

        def background(n):
            while True:
                s = "".join(rng.choice("ACGT") for _ in range(n))
                if not ssr.find_repeats(s, min_len=10) and "TTG" not in s[-12:]:
                    return s
        with_site = 0
        seq_parts = []
        planted = []
        for i in range(60):
            bg = background(200)
            plant = i % 3 == 0
            gap = (i // 3) % 4
            filler = "CCTC"[:gap]
            unit = ["AGA", "GCAA"][i % 2] if gap == 0 else ["GAA", "GCAA"][i % 2]
            core = ("TTGC" if plant else "CTCC") + filler + unit * 8 + "TCTCA"
            if i % 4 == 1:
                core = ssr.revcomp(core)
            seq_parts.append(bg + core)
            planted.append(plant)
        seq = "".join(seq_parts) + background(200)
        reps = [r for r in ssr.find_repeats(seq, min_len=20)
                if ssr.canonical(r[3])[0] in ("AAG", "AAGC")]
        self.assertEqual(len(reps), 60)
        for s, e, p, u in reps:
            flank5, run = ssr.oriented(seq, s, e, ssr.canonical(u)[1])
            with_site += ssr.has_site(ssr.half_sites(flank5, run), 0, 3)
        self.assertEqual(with_site, sum(planted))


class GeneRule(unittest.TestCase):
    def row(self, aa, nuc="", dbd="", aid="", cbd="", pfam_dbd=""):
        return {"aa": str(aa), "cc228_nuc_score": nuc, "cc228_dbd_score": dbd,
                "Sigma54_AID_score": aid, "Sigma54_CBD_score": cbd, "Sigma54_DBD_score": pfam_dbd}

    def test_rules(self):
        self.assertEqual(genedef.best_rule(self.row(411, "244.9", "299.1", pfam_dbd="33.3")), "strict")
        self.assertEqual(genedef.best_rule(self.row(365, "34.2", "23.2")), "main")
        self.assertEqual(genedef.best_rule(self.row(250, "200", "200")), "loose")     # too short
        self.assertEqual(genedef.best_rule(self.row(800, "200", "200")), "loose")     # too long
        self.assertEqual(genedef.best_rule(self.row(120, "80")), "loose")             # nuclease-part fragment
        self.assertEqual(genedef.best_rule(self.row(150, "", "150", pfam_dbd="30")), "loose")
        # one part alone, weakly: an unrelated GIY-YIG nuclease, or a sigma-54 piece
        self.assertEqual(genedef.best_rule(self.row(427, "37.6")), "")
        self.assertEqual(genedef.best_rule(self.row(160, "", "43.5", pfam_dbd="226.1")), "")
        self.assertEqual(genedef.best_rule(self.row(160, "", "70", pfam_dbd="226.1")), "")
        # a real sigma-54
        self.assertEqual(genedef.best_rule(self.row(480, "", "38.0", "55", "200", "220")), "")
        self.assertEqual(genedef.best_rule(self.row(400, "200", "200", "30")), "")    # has Sigma54_AID
        self.assertEqual(genedef.best_rule(self.row(400, "200", "200", "", "25")), "")
        self.assertEqual(genedef.best_rule(self.row(400, "24.9", "50")), "loose")
        self.assertEqual(genedef.best_rule(self.row(400, "14.9", "9")), "")


class Geometry(unittest.TestCase):
    def test_relate_plus_strand_gene(self):
        gene = {"begin": 1001, "end": 2000, "strand": "+"}        # letters 1000..1999, 0-based
        self.assertEqual(collect.relate(2100, 2122, "+", gene), (100, "downstream", 1))
        self.assertEqual(collect.relate(2100, 2122, "-", gene), (100, "downstream", 0))
        self.assertEqual(collect.relate(900, 1000, "+", gene), (0, "upstream", 1))
        self.assertEqual(collect.relate(880, 900, "+", gene), (100, "upstream", 1))
        self.assertEqual(collect.relate(1500, 1520, "-", gene), (0, "inside", 0))
        self.assertEqual(collect.relate(2000, 2020, "+", gene), (0, "downstream", 1))

    def test_relate_minus_strand_gene(self):
        gene = {"begin": 1001, "end": 2000, "strand": "-"}
        self.assertEqual(collect.relate(880, 900, "-", gene), (100, "downstream", 1))
        self.assertEqual(collect.relate(2100, 2122, "+", gene), (100, "upstream", 0))
        self.assertEqual(collect.relate(2100, 2122, "b", gene), (100, "upstream", 1))

    def test_coding_status(self):
        genes = [(101, 400, 1, 0, 0, ""), (501, 800, -1, 0, 0, "")]   # 0-based 100..400, 500..800
        cs = scan_genomes.coding_status
        # run and its 7-letter site window inside the first gene, same strand, in frame
        self.assertEqual(cs(genes, 130, 151, "+"), ("coding", 1, "+", 1, 0))
        self.assertEqual(cs(genes, 131, 152, "+")[4], 1)
        # opposite orientation: antisense, no frame
        self.assertEqual(cs(genes, 130, 151, "-"), ("coding", 1, "+", 0, ""))
        # run starts 3 letters into the gene: the site window sticks out
        self.assertEqual(cs(genes, 103, 124, "+")[0], "partial")
        # for a "-" run the window is on the right
        self.assertEqual(cs(genes, 103, 124, "-")[0], "coding")
        self.assertEqual(cs(genes, 376, 397, "-")[0], "partial")
        # between the genes
        self.assertEqual(cs(genes, 420, 441, "+"), ("noncoding", "", "", "", ""))
        # minus-strand gene: sense for a "-" run; frame counted from the gene's own start
        self.assertEqual(cs(genes, 600, 621, "-"), ("coding", 2, "-", 1, (800 - 621) % 3))


class Census(unittest.TestCase):
    def archive(self):
        import gzip
        import io
        import tarfile
        faa1 = b">c1_1 # 3 # 302 # 1 # ID=1_1;partial=00\nMKV*\n>c1_2 # 400 # 700 # -1 # ID=1_2\nMAA\nGG*\n"
        raw = io.BytesIO()
        with tarfile.open(fileobj=raw, mode="w:gz") as tar:
            for name, data in [("protein_faa_reps/readme.log", b"hello"),
                               ("protein_faa_reps/bacteria/RS_GCF_000000001.1_protein.faa.gz", gzip.compress(faa1)),
                               ("protein_faa_reps/bacteria/GB_GCA_000000002.3_protein.faa.gz", gzip.compress(b""))]:
                info = tarfile.TarInfo(name)
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
        return raw.getvalue()

    def test_tar_stream_in_odd_chunks(self):
        blob = self.archive()
        for step in (1, 7, 513, len(blob)):
            chunks = (blob[i:i + step] for i in range(0, len(blob), step))
            members = list(census_stream.tar_members(chunks))
            self.assertEqual([m[0].rsplit("/", 1)[-1] for m in members],
                             ["readme.log", "RS_GCF_000000001.1_protein.faa.gz",
                              "GB_GCA_000000002.3_protein.faa.gz"])
            self.assertEqual(members[0][1], b"hello")
            self.assertEqual(census_stream.parse_faa(members[2][1]), [])
            self.assertEqual(census_stream.parse_faa(members[1][1]),
                             [("c1_1|3|302|1", "MKV"), ("c1_2|400|700|-1", "MAAGG")])

    def test_accession(self):
        self.assertEqual(census_stream.accession_of("x/bacteria/RS_GCF_000000001.1_protein.faa.gz"),
                         "GCF_000000001.1")
        self.assertEqual(census_stream.accession_of("x/archaea/GB_GCA_000000002.3_protein.faa.gz"),
                         "GCA_000000002.3")
        self.assertIsNone(census_stream.accession_of("protein_faa_reps/gtdb_release_tk.log"))


class Strains(unittest.TestCase):
    def setUp(self):
        rng = random.Random(11)
        self.rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
        self.left, self.right = self.rand(150), self.rand(150)
        self.rng = rng

    def mutate(self, seq, positions):
        s = list(seq)
        for i in positions:
            s[i] = "A" if s[i] != "A" else "C"
        return "".join(s)

    def test_same_locus_other_length(self):
        genome = [("c1", self.rand(500) + self.left + "GAA" * 12 + self.right + self.rand(500))]
        c = strains.find_copy(genome, self.left, self.right, 3, "AAG")
        self.assertEqual((c["strand"], c["start"], c["end"], len(c["tract"]), c["mismatches"],
                          c["pure"], c["candidates"]), ("+", 650, 686, 36, 0, True, 1))

    def test_reverse_strand_and_flank_mismatches(self):
        left = self.mutate(self.left, [149, 140, 60])         # also breaks the seed next to the repeat
        right = self.mutate(self.right, [5, 100])
        fwd = self.rand(300) + left + "GAA" * 9 + right + self.rand(300)
        c = strains.find_copy([("x", self.rand(400)), ("c2", ssr.revcomp(fwd))],
                              self.left, self.right, 3, "AAG")
        self.assertEqual((c["contig"], c["strand"], len(c["tract"]), c["mismatches"], c["pure"]),
                         ("c2", "-", 27, 5, True))

    def test_impure_or_missing(self):
        genome = [("c1", self.rand(300) + self.left + "GAAGAAGTAGAAGAAGAA" + self.right + self.rand(300))]
        self.assertFalse(strains.find_copy(genome, self.left, self.right, 3, "AAG")["pure"])
        self.assertIsNone(strains.find_copy([("c1", self.rand(2000))], self.left, self.right, 3, "AAG"))
        # too many flank differences
        left = self.mutate(self.left, range(0, 150, 4))
        genome = [("c1", self.rand(300) + left + "GAA" * 9 + self.right + self.rand(300))]
        self.assertIsNone(strains.find_copy(genome, self.left, self.right, 3, "AAG"))
        # flank cut by the contig end
        genome = [("c1", self.left[50:] + "GAA" * 9 + self.right + self.rand(300))]
        self.assertIsNone(strains.find_copy(genome, self.left, self.right, 3, "AAG"))

    def test_pairs(self):
        a = dict(left=self.left, right=self.right, tract="GAA" * 8)
        b = dict(left=self.mutate(self.left, [3]), right=self.mutate(self.right, [7, 9]), tract="GAA" * 9)
        self.assertEqual(strains.pair_class(a, b), (3, True))
        self.assertEqual(strains.pair_class(a, dict(a)), (0, False))


if __name__ == "__main__":
    unittest.main(verbosity=1)
