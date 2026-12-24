"""Unit tests on hand-made sequences. Run: python -I scripts/test_cc143.py

The profile for the tests is built from 60 rows of the Rfam 5S seed alignment
kept in test_data/mini_seed.txt, so the tests need no download. The test
genes are 8 other rows of the same alignment, placed in random DNA.
"""
import random
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build_listing  # noqa: E402
import build_profile  # noqa: E402
import classify       # noqa: E402
import fives          # noqa: E402
import junction_stats as js_  # noqa: E402
import junctions      # noqa: E402
import planted        # noqa: E402
import scan           # noqa: E402
import stream_filter  # noqa: E402
import junction_in_genome  # noqa: E402

L = 120


def load_fixture():
    profile, genes = [], []
    for line in (HERE / "test_data" / "mini_seed.txt").read_text().splitlines():
        if line.startswith("profile "):
            profile.append(line.split()[1])
        elif line.startswith("gene "):
            genes.append(line.split()[1])
    return profile, genes


PROFILE_ROWS, GENE_ROWS = load_fixture()
HMM2 = fives.build_hmm("test_x2", PROFILE_ROWS, 2)


def random_dna(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def gene(i):
    """Test gene i without gaps."""
    return GENE_ROWS[i].replace("-", "")


def cut_index(i, position):
    """Index in gene i of the letter lined up with profile position
    `position` (1-based), or of the next letter if that position is a gap."""
    return sum(1 for ch in GENE_ROWS[i][:position - 1] if ch != "-")


def permute(i, position, linker=""):
    """Gene i with the part from `position` on moved to the front."""
    g, k = gene(i), cut_index(i, position)
    return g[k:] + linker + g[:k]


def contig(insert, seed, left=20000, right=20000):
    return random_dna(left, seed) + insert + random_dna(right, seed + 1000)


def loci_of(seq, join=True):
    return fives.chain(fives.search(HMM2, [("c1", seq)]), L, join)


def classes(seq, **rule):
    return sorted(fives.call_locus(loc, L, **rule) for loc in loci_of(seq))


class Helpers(unittest.TestCase):
    def test_ranges_round_trip(self):
        pos = [3, 4, 5, 9, 120, 121, 122]
        self.assertEqual(scan.ranges(pos), "3-5,9-9,120-122")
        self.assertEqual(scan.unranges(scan.ranges(pos)), pos)
        self.assertEqual(scan.unranges(""), [])

    def test_revcomp(self):
        self.assertEqual(fives.revcomp("AACGT"), "ACGTT")

    def test_lined_up_skips_inserts_and_gaps(self):
        # profile text: positions 5,6,(insert),7,8 ; target has a gap at 7
        self.assertEqual(fives.lined_up(5, "ac.gt", "ACT-T"), [5, 6, 8])

    def test_measures(self):
        m = fives.measures(list(range(47, 121)) + list(range(121, 168)), L)
        self.assertEqual((m["a"], m["b"], m["c5"], m["d"]), (74, 19, 0, 47))
        self.assertEqual((m["first"], m["last"]), (47, 167))
        self.assertEqual(m["covered"], 120)
        self.assertEqual(m["repeat"], 1)          # position 167 repeats 47

    def test_measures_ordinary(self):
        m = fives.measures(range(1, 121), L)
        self.assertEqual((m["a"], m["b"], m["c5"], m["d"], m["repeat"]), (120, 0, 19, 0, 0))

    def test_profile_has_one_position_per_column(self):
        self.assertEqual(HMM2.M, 2 * L)
        self.assertEqual(fives.build_hmm("one", PROFILE_ROWS, 1).M, L)
        with self.assertRaises(ValueError):
            fives.build_hmm("bad", [PROFILE_ROWS[0], PROFILE_ROWS[1][:-1]], 1)

    def test_consensus_rows_keeps_marked_columns(self):
        rows = {"s1": "AC.gU", "s2": "A-uGU"}
        gc = {"RF": "ac.gu", "SS_cons": "<<.>>"}
        aligned, ss = fives.consensus_rows(rows, gc)
        self.assertEqual(aligned, ["ACGT", "A-GT"])
        self.assertEqual(ss, "<<>>")

    def test_folded_row_puts_a_permuted_gene_back_in_order(self):
        seq = contig(permute(0, 47), 1)
        hit = [h for h in fives.search(HMM2, [("c1", seq)]) if h["evalue"] < 1e-3][0]
        row = build_profile.folded_row(hit, L)
        self.assertEqual(len(row), L)
        same = sum(1 for x, y in zip(row, GENE_ROWS[0]) if x == y and x != "-")
        self.assertGreaterEqual(same, 110)


class Calls(unittest.TestCase):
    def test_random_dna_has_no_gene(self):
        seq = random_dna(60000, 7)
        self.assertEqual(fives.call_genome(loci_of(seq), L), "not_detected")

    def test_ordinary_gene_both_strands(self):
        for i in range(len(GENE_ROWS)):
            seq = contig(gene(i), 10 + i)
            loci = [x for x in loci_of(seq) if x["evalue"] <= fives.MAX_E]
            self.assertEqual([fives.call_locus(x, L) for x in loci], ["ordinary"], i)
            self.assertEqual(loci[0]["strand"], "+")
            self.assertLessEqual(abs(loci[0]["start"] - 20000), 25)   # ends may be trimmed
            rc = fives.revcomp(seq)
            loci = [x for x in loci_of(rc) if x["evalue"] <= fives.MAX_E]
            self.assertEqual([fives.call_locus(x, L) for x in loci], ["ordinary"], i)
            self.assertEqual(loci[0]["strand"], "-")
            self.assertEqual(fives.call_genome(loci_of(rc), L), "ordinary")

    def test_permuted_gene_is_called_permuted(self):
        # 8 genes, with and without a 4-letter loop between the halves, both
        # strands. The small test profile lines up one of the genes only in
        # part, so a few misses are allowed.
        found = total = 0
        for i in range(len(GENE_ROWS)):
            for linker in ("", "TTCG"):
                seq = contig(permute(i, 47, linker), 30 + i)
                for s in (seq, fives.revcomp(seq)):
                    total += 1
                    got = fives.call_genome(loci_of(s), L)
                    if got == "permuted":
                        found += 1
                    else:
                        self.assertEqual(got, "ordinary", (i, linker))
        self.assertGreaterEqual(found, total - 4)

    def test_permuted_locus_reports_the_break(self):
        loc = [x for x in loci_of(contig(permute(3, 47), 41)) if x["evalue"] <= fives.MAX_E][0]
        self.assertLessEqual(abs(loc["first"] - 47), 8)
        seq = contig(permute(3, 47), 41)
        self.assertEqual(loc["seq"], seq[loc["start"]:loc["end"]])

    def test_tandem_ordinary_pair_is_never_permuted(self):
        # Two ordinary genes back to back contain "second half, first half"
        # across their boundary. They must not be called permuted.
        for i in range(len(GENE_ROWS)):
            for spacer in (0, 3, 10, 40, 150):
                seq = contig(gene(i) + random_dna(spacer, 99) + gene(i), 50 + i)
                self.assertEqual(fives.call_genome(loci_of(seq), L), "ordinary", (i, spacer))
                self.assertEqual(fives.call_genome(loci_of(fives.revcomp(seq)), L),
                                 "ordinary", (i, spacer))

    def test_literal_rule_calls_a_tight_tandem_pair_permuted(self):
        # Shows why the guard is there: without it the page's sentence, read
        # literally, calls two ordinary genes with no spacer "permuted".
        seq = contig(gene(3) + gene(3), 60)
        self.assertEqual(fives.call_genome(loci_of(seq), L, guards=False), "permuted")
        self.assertEqual(fives.call_genome(loci_of(seq), L), "ordinary")

    def test_contig_starting_inside_a_tandem_pair(self):
        # A contig that begins in the middle of the first gene of a pair:
        # second half of gene 1, then all of gene 2. Where the search lines
        # up all of gene 2 the guard calls it "tandem". Where it lines up only
        # the start of gene 2 the locus cannot be told from a permuted gene by
        # its alignment; it must then carry the "edge" flag.
        guarded = 0
        for i in range(len(GENE_ROWS)):
            g = gene(i)
            seq = g[cut_index(i, 47):] + g + random_dna(20000, 70 + i)
            loci = loci_of(seq)
            for loc in loci:
                if fives.call_locus(loc, L) == "permuted":
                    self.assertIn("edge", fives.flags(loc, loci), i)
            guarded += fives.call_genome(loci, L) == "ordinary"
        self.assertGreaterEqual(guarded, 6)

    def test_flags(self):
        seq = contig(permute(1, 40) + random_dna(190, 5) + permute(1, 40), 80)
        loci = [x for x in loci_of(seq) if x["evalue"] <= fives.MAX_E]
        self.assertEqual([fives.flags(x, loci) for x in loci], [[], []])   # 190 apart
        seq = contig(permute(1, 40) + random_dna(30, 5) + permute(1, 40), 80)
        loci = [x for x in loci_of(seq) if x["evalue"] <= fives.MAX_E]
        self.assertTrue(all("neighbour" in fives.flags(x, loci) for x in loci))

    def test_two_permuted_genes_in_a_row(self):
        seq = contig(permute(1, 40) + random_dna(190, 5) + permute(1, 40), 80)
        self.assertEqual(classes(seq).count("permuted"), 2)

    def test_gene_with_a_long_insertion_is_joined(self):
        # a 45-letter insertion in the middle: the search reports two pieces
        p = permute(3, 47)
        seq = contig(p[:60] + random_dna(45, 3) + p[60:], 90)
        raw = fives.search(HMM2, [("c1", seq)])
        self.assertEqual(len(raw), 2)
        self.assertEqual(fives.call_genome(fives.chain(raw, L, join=False), L), "ordinary")
        loci = fives.chain(raw, L)
        self.assertEqual([x["n_pieces"] for x in loci], [2])
        self.assertEqual(fives.call_genome(loci, L), "permuted")
        # the joined locus carries the genome letters from its start to its end
        self.assertEqual(loci[0]["seq"], seq[loci[0]["start"]:loci[0]["end"]])
        # the same on the other strand
        raw = fives.search(HMM2, [("c1", fives.revcomp(seq))])
        loci = fives.chain(raw, L)
        self.assertEqual([x["n_pieces"] for x in loci], [2])
        rc = fives.revcomp(seq)
        self.assertEqual(loci[0]["seq"], fives.revcomp(rc[loci[0]["start"]:loci[0]["end"]]))

    def test_reading_that_joins_only_strong_pieces(self):
        # here the first piece is weaker than E 0.05: the main reading still
        # joins it, the strong-pieces reading does not use it at all
        p = permute(3, 47)
        seq = contig(p[:45] + random_dna(45, 3) + p[45:], 90)
        raw = fives.search(HMM2, [("c1", seq)])
        self.assertEqual(sorted(h["evalue"] <= fives.MAX_E for h in raw), [False, True])
        self.assertEqual(classify.genome_call(raw, L), "permuted")
        self.assertEqual(classify.genome_call(raw, L, strong_only=True), "ordinary")

    def test_break_outside_the_pages_window(self):
        # Break at position 95 leaves 26 positions before the middle: fewer
        # than the 40 the page's rule asks for. The any-position rule finds it.
        seq = contig(permute(3, 95), 100)
        self.assertEqual(fives.call_genome(loci_of(seq), L), "ordinary")
        self.assertEqual(fives.call_genome(loci_of(seq), L, any_position=True), "permuted")

    def test_score_cutoff(self):
        seq = contig(permute(3, 47), 41)
        self.assertEqual(fives.call_genome(loci_of(seq), L, min_bits=1000), "ordinary")
        self.assertEqual(classes(seq, min_bits=1000).count("low"), 1)
        self.assertEqual(fives.call_genome(loci_of(seq), L, max_e=1e-300), "not_detected")


class Flags(unittest.TestCase):
    def loc(self, **kw):
        base = {"contig": "c", "strand": "+", "start": 500, "end": 620, "room_before": 500,
                "room_after": 900}
        base.update(kw)
        return base

    def test_edge_flag(self):
        a = self.loc()
        self.assertEqual(fives.flags(a, [a]), [])
        self.assertEqual(fives.flags(self.loc(room_before=10), []), ["edge"])
        self.assertEqual(fives.flags(self.loc(room_after=3), []), ["edge"])
        self.assertEqual(fives.flags(self.loc(room_after=11), []), [])
        # a gap of unknown letters right next to the gene counts as an end
        self.assertEqual(fives.flags(self.loc(flank_before="ACGT" * 30 + "NNNNNACGT"), []), ["edge"])
        self.assertEqual(fives.flags(self.loc(flank_after="acgnn" + "ACGT" * 30), []), ["edge"])
        self.assertEqual(fives.flags(self.loc(flank_before="NNNN" + "ACGT" * 30,
                                              flank_after="ACGT" * 30 + "NNNN"), []), [])

    def test_neighbour_flag(self):
        a = self.loc()
        near = self.loc(start=660, end=780)
        far = self.loc(start=700, end=820)
        other_strand = self.loc(start=660, end=780, strand="-")
        self.assertEqual(fives.flags(a, [a, near]), ["neighbour"])
        self.assertEqual(fives.flags(a, [a, far]), [])
        self.assertEqual(fives.flags(a, [a, other_strand]), [])


class Chain(unittest.TestCase):
    def piece(self, start, end, first, last, strand="+", bits=30.0):
        return {"contig": "c", "contig_len": 5000, "strand": strand, "start": start,
                "end": end, "bits": bits, "evalue": 1e-6, "hmm_from": first, "hmm_to": last,
                "positions": list(range(first, last + 1)), "seq": "A" * (end - start),
                "room_before": start, "room_after": 5000 - end, "flank_after": "C" * 150}

    def test_two_pieces_of_one_permuted_gene(self):
        loci = fives.chain([self.piece(100, 180, 46, 127), self.piece(210, 268, 114, 172)], L)
        self.assertEqual(len(loci), 1)
        self.assertEqual(loci[0]["n_pieces"], 2)
        self.assertEqual((loci[0]["start"], loci[0]["end"]), (100, 268))
        self.assertEqual(len(loci[0]["seq"]), 168)
        self.assertEqual(fives.call_locus(loci[0], L), "permuted")
        self.assertEqual(len(fives.chain([self.piece(100, 180, 46, 127),
                                          self.piece(210, 268, 114, 172)], L, join=False)), 2)

    def test_second_piece_reported_in_copy_one_is_moved_up(self):
        # the start of the gene (positions 1-50) found after its end (47-120)
        loci = fives.chain([self.piece(100, 174, 47, 120), self.piece(180, 230, 1, 50)], L)
        self.assertEqual(len(loci), 1)
        self.assertEqual(loci[0]["last"], 170)
        self.assertEqual(fives.call_locus(loci[0], L), "permuted")

    def test_copy_two_hit_is_moved_down(self):
        loci = fives.chain([self.piece(100, 216, 121, 236)], L)
        self.assertEqual((loci[0]["first"], loci[0]["last"]), (1, 116))
        self.assertEqual(fives.call_locus(loci[0], L), "ordinary")

    def test_two_whole_genes_are_not_joined(self):
        loci = fives.chain([self.piece(100, 220, 1, 120), self.piece(230, 350, 121, 240)], L)
        self.assertEqual(len(loci), 2)
        self.assertEqual({fives.call_locus(x, L) for x in loci}, {"ordinary"})

    def test_far_pieces_and_other_strand_are_not_joined(self):
        self.assertEqual(len(fives.chain([self.piece(100, 180, 46, 127),
                                          self.piece(400, 458, 114, 172)], L)), 2)
        self.assertEqual(len(fives.chain([self.piece(100, 180, 46, 127),
                                          self.piece(210, 268, 114, 172, strand="-")], L)), 2)

    def test_minus_strand_order(self):
        # on the minus strand the first piece of the gene has the higher coordinates
        loci = fives.chain([self.piece(100, 158, 114, 172, "-"), self.piece(188, 268, 46, 127, "-")], L)
        self.assertEqual(len(loci), 1)
        self.assertEqual(fives.call_locus(loci[0], L), "permuted")

    def test_tandem_guard_on_whole_second_gene(self):
        loc = fives.chain([self.piece(0, 194, 47, 240)], L)[0]
        self.assertEqual(fives.call_locus(loc, L), "tandem")
        self.assertEqual(fives.call_locus(loc, L, guards=False), "permuted")

    def test_permuted_gene_whose_ends_overlap_is_not_tandem(self):
        # as seen in real genomes: positions 18-120 then 1-51 (34 covered twice)
        loc = fives.chain([self.piece(0, 154, 18, 171)], L)[0]
        self.assertEqual(loc["repeat"], 34)
        self.assertEqual(fives.call_locus(loc, L), "permuted")

    def test_gene_start_in_copy_one_is_tandem(self):
        loc = fives.chain([self.piece(0, 150, 5, 150)], L)[0]
        self.assertEqual(fives.call_locus(loc, L), "tandem")

    def test_weak_locus(self):
        h = self.piece(100, 216, 1, 116)
        h["evalue"] = 0.2
        self.assertEqual(fives.call_locus(fives.chain([h], L)[0], L), "weak")
        self.assertEqual(fives.call_genome(fives.chain([h], L), L), "not_detected")


class Listing(unittest.TestCase):
    def rows(self):
        out = []
        def add(acc, phylum, genus, species, rep="t"):
            out.append({"accession": acc, "gtdb_representative": rep,
                        "gtdb_taxonomy": f"d__Archaea;p__{phylum};c__C;o__O;f__F;g__{genus};s__{species}",
                        **{k: "0" for k in build_listing.KEEP}})
        add("GB_GCA_000000001.1", "Asgardarchaeota", "A1", "A1 x")
        add("GB_GCA_000000002.1", "Asgardarchaeota", "A1", "A1 y")
        add("GB_GCA_000000003.1", "Asgardarchaeota", "A1", "A1 y", rep="f")
        for i in range(5):
            add(f"RS_GCF_00000001{i}.1", "Halobacteriota", "H1", f"H1 s{i}")
        add("GB_GCA_000000020.1", "Halobacteriota", "H2", "H2 s")
        add("GB_GCA_000000021.1", "Thermoproteota", "H2", "H2 t")   # same genus name, other phylum
        return out

    def test_two_per_genus_and_all_asgard(self):
        asgard, other = build_listing.choose(self.rows())
        self.assertEqual([r["accession"] for r in asgard], ["GCA_000000001.1", "GCA_000000002.1"])
        self.assertEqual(len(other), 4)
        self.assertEqual(sum(1 for r in other if r["genus"] == "H1"), 2)
        self.assertEqual(sum(1 for r in other if r["genus"] == "H2"), 2)
        again = build_listing.choose(self.rows())[1]
        self.assertEqual([r["accession"] for r in other], [r["accession"] for r in again])


class Planted(unittest.TestCase):
    def hit(self, hmm_from, hmm_text, target_text):
        pos = fives.lined_up(hmm_from, hmm_text, target_text)
        return {"hmm_from": hmm_from, "hmm_text": hmm_text, "target_text": target_text,
                "positions": pos, "seq": target_text.replace("-", "")}

    def test_letter_index_counts_inserts_and_gaps(self):
        #            profile 10 11 12 .  13 14      target has an extra letter and a gap
        h = self.hit(10, "acg.ta", "AC-TTA")
        self.assertEqual(planted.letter_index(h, 10), 0)
        self.assertEqual(planted.letter_index(h, 12), 2)
        self.assertEqual(planted.letter_index(h, 13), 3)   # after the extra letter
        self.assertEqual(planted.letter_index(h, 14), 4)
        self.assertEqual(planted.letter_index(h, 99), 5)

    def test_constructs_from_a_real_search_hit(self):
        # the gene may be reported in copy 1 or copy 2, or reach a few letters
        # back across the middle: the planted break must still be where asked
        for i in (0, 3):
            seq = contig(gene(i), 300 + i)
            hit = max(fives.search(HMM2, [("c1", seq)]), key=lambda h: h["bits"])
            c = planted.constructs(hit, "ordinary", random.Random(1))
            g = hit["seq"]
            self.assertEqual(c["ordinary"], g)
            self.assertEqual(c["tandem0"], g + g)
            self.assertEqual(len(c["tandem20"]), 2 * len(g) + 20)
            for p in planted.BREAKS:
                k = len(g) - (c[f"perm{p}"] + c[f"perm{p}"]).index(g)   # rotation offset
                self.assertEqual(sorted(c[f"perm{p}"]), sorted(g))
                self.assertLessEqual(abs(k % len(g) - (p - 1)), 12, (i, p))
            self.assertIn("TTCG", c["perm47_loop"])
            loci = loci_of(contig(c["perm47"], 310 + i))
            self.assertEqual(fives.call_genome(loci, L), "permuted")

    def test_no_construct_where_the_gene_cannot_be_cut(self):
        # a gene whose lined-up part starts at position 18 has nothing before
        # position 15 to move: perm15 would be the unchanged gene
        seq = contig(gene(3)[cut_index(3, 18):], 320)
        hit = max(fives.search(HMM2, [("c1", seq)]), key=lambda h: h["bits"])
        self.assertGreater((min(hit["positions"]) - 1) % L + 1, 15)
        c = planted.constructs(hit, "ordinary", random.Random(1))
        self.assertNotIn("perm15", c)
        self.assertIn("perm47", c)
        self.assertNotIn(c["ordinary"], [v for k, v in c.items() if k.startswith("perm")])

    def test_unpermuted_construct_is_ordinary(self):
        seq = contig(permute(3, 47), 320)
        hit = max(fives.search(HMM2, [("c1", seq)]), key=lambda h: h["bits"])
        c = planted.constructs(hit, "permuted", random.Random(1))
        self.assertEqual(c["as_found"], hit["seq"])
        self.assertEqual(fives.call_genome(loci_of(contig(c["unpermuted"], 321)), L), "ordinary")
        self.assertEqual(fives.call_genome(loci_of(contig(c["as_found"], 322)), L), "permuted")

    def test_plant_puts_every_piece_where_it_says(self):
        rng = random.Random(5)
        contigs = [("big", random_dna(60000, 1)), ("small", random_dna(500, 2))]
        hits = [{"contig": "big", "start": 30000, "end": 30120}]
        pieces = {"a": "A" * 50, "b": "C" * 70, "c": "G" * 60}
        new, where = planted.plant(contigs, hits, pieces, rng)
        seq = dict(new)["big"]
        self.assertEqual(len(seq), 60000 + 180)
        self.assertEqual(dict(new)["small"], contigs[1][1])     # too short to be used
        for label, piece in pieces.items():
            _, a, b = where[label]
            self.assertIn(seq[a:b], (piece, fives.revcomp(piece)))
            self.assertFalse(30000 - planted.KEEP_AWAY <= a <= 30120 + planted.KEEP_AWAY + 180)
        spots = sorted(a for _, a, _ in where.values())
        self.assertTrue(all(y - x >= planted.SPACING for x, y in zip(spots, spots[1:])))
        self.assertIsNone(planted.plant([("tiny", random_dna(1300, 3))], [], pieces, rng))
        # several contigs: every piece lands in the contig it is reported in
        many = [(f"c{i}", random_dna(4000, 40 + i)) for i in range(6)]
        new, where = planted.plant(many, [], pieces, rng)
        self.assertEqual(sum(len(s) for _, s in new), 6 * 4000 + 180)
        for label, piece in pieces.items():
            name, a, b = where[label]
            self.assertIn(dict(new)[name][a:b], (piece, fives.revcomp(piece)))

    def test_best_gene_needs_a_near_complete_gene(self):
        seq = contig(gene(3), 330)
        hits = fives.search(HMM2, [("c1", seq)])
        got = planted.best_gene(hits)
        self.assertEqual(got[1], "ordinary")
        frag = fives.search(HMM2, [("c1", contig(gene(3)[:50], 331))])
        self.assertIsNone(planted.best_gene(frag))


class StreamFilter(unittest.TestCase):
    def test_any_29_letter_match_is_found(self):
        target = random_dna(400, 1).encode()
        kmers = stream_filter.kmer_set([target])
        junk = random_dna(151, 2).encode()
        self.assertFalse(stream_filter.matches(junk, kmers))
        for offset in range(0, 60):
            for start in (0, 37, 371):
                read = junk[:offset] + target[start:start + 29] + junk[offset + 29:]
                self.assertTrue(stream_filter.matches(read, kmers), (offset, start))
                self.assertTrue(stream_filter.matches(stream_filter.revcomp(read), kmers))

    def gz(self, records):
        import gzip as gz
        return gz.compress(b"".join(b"@%s\n%s\n+\n%s\n" % r for r in records))

    def records(self, n, mate, seed):
        rng = random.Random(seed)
        return [(b"r%d/%d" % (i, mate), "".join(rng.choice("ACGT") for _ in range(50)).encode(),
                 b"I" * 50) for i in range(n)]

    def readers(self, *payloads, block=1 << 20, opener=None):
        out = []
        for data in payloads:
            op = opener(data) if opener else (lambda d: (lambda url, offset: __import__("io").BytesIO(d[offset:])))(data)
            out.append(stream_filter.Reader(
                stream_filter.Stream("u", len(data), opener=op, wait=0.0), block))
        return out

    def test_lines_from_several_gzip_members_in_odd_chunks(self):
        recs = self.records(40, 1, 3)
        data = self.gz(recs[:15]) + self.gz(recs[15:])        # two gzip members
        for size in (1, 7, 64, 10 ** 6):
            (r,) = self.readers(data, block=size)
            while not r.done:
                r.more()
            self.assertEqual(len(r.lines), 160)
            self.assertEqual(r.lines[1::4], [x[1] for x in recs])

    def kept_lines(self, out):
        import gzip as gz
        return gz.decompress(out.getvalue()).split(b"\n") if out.getvalue() else []

    def test_pairs_and_filter(self):
        import io
        r1, r2 = self.records(30, 1, 4), self.records(30, 2, 5)
        target = r2[7][1] + r1[20][1]
        kmers = stream_filter.kmer_set([target])
        for every in (1000000, 5):       # one output member, or one per 5 pairs
            out = io.BytesIO()
            total, kept, back = stream_filter.filter_run(
                self.readers(self.gz(r1), self.gz(r2), block=300), kmers, out, every=every)
            self.assertEqual((total, kept, back), (30, 2, 0))
            lines = self.kept_lines(out)
            self.assertEqual(lines[0], b"@7 r7/1")
            self.assertEqual(lines[5], r2[7][1])
            self.assertEqual(lines[8], b"@20 r20/1")
            self.assertEqual(len(lines), 17)

    def test_max_pairs_stops_early(self):
        import io
        r1, r2 = self.records(30, 1, 4), self.records(30, 2, 5)
        kmers = stream_filter.kmer_set([r1[3][1], r1[25][1]])
        out = io.BytesIO()
        total, kept, _ = stream_filter.filter_run(
            self.readers(self.gz(r1), self.gz(r2)), kmers, out, max_pairs=10)
        self.assertEqual((total, kept), (10, 1))

    def test_files_of_different_length_are_an_error(self):
        import io
        r1, r2 = self.records(30, 1, 4), self.records(29, 2, 5)
        with self.assertRaises(ValueError):
            stream_filter.filter_run(self.readers(self.gz(r1), self.gz(r2)), set(), io.BytesIO())

    def test_mismatched_read_names_are_an_error(self):
        import io
        r1 = self.records(3, 1, 4)
        r2 = [(b"x%d/2" % i, s, q) for i, (_, s, q) in enumerate(self.records(3, 2, 5))]
        with self.assertRaises(stream_filter.Corrupt):
            stream_filter.filter_run(self.readers(self.gz(r1), self.gz(r2)), set(), io.BytesIO())

    def test_damaged_bytes_are_fetched_again(self):
        # the second file arrives damaged once, in the middle: a stretch of
        # the compressed bytes is replaced. The result must be the same as
        # from clean data, and the md5 must be that of the true file.
        import hashlib
        import io
        r1, r2 = self.records(3000, 1, 4), self.records(3000, 2, 5)
        g1, g2 = self.gz(r1), self.gz(r2)
        kmers = stream_filter.kmer_set([r1[i][1] for i in range(0, 3000, 100)])
        clean = io.BytesIO()
        want = stream_filter.filter_run(self.readers(g1, g2, block=4096), kmers, clean, every=500)
        self.assertEqual(want, (3000, 30, 0))
        # "twice": the damage comes back when the bytes are asked for again,
        # so the filter has to go back a second time, and then further
        for kind, bad_times in (("garbage", 1), ("skipped", 1), ("garbage", 3), ("skipped", 5)):
            served = []

            def opener(data, kind=kind, served=served, bad_times=bad_times):
                def op(url, offset):
                    cut = len(data) // 2
                    if data is not g2 or len(served) >= bad_times or offset > cut:
                        return io.BytesIO(data[offset:])
                    served.append(1)
                    if kind == "garbage":
                        payload = data[:cut] + bytes(200) + data[cut + 200:]
                    else:
                        payload = data[:cut] + data[cut + 300:]
                    return io.BytesIO(payload[offset:])
                return op

            out = io.BytesIO()
            readers = self.readers(g1, g2, block=4096, opener=opener)
            got = stream_filter.filter_run(readers, kmers, out, every=500)
            self.assertEqual(got[:2], (3000, 30), kind)
            self.assertGreaterEqual(got[2], bad_times, kind)
            self.assertEqual(self.kept_lines(out), self.kept_lines(clean), kind)
            self.assertEqual(readers[1].stream.md5.hexdigest(), hashlib.md5(g2).hexdigest(), kind)

    def test_snapshot_and_restore(self):
        recs = self.records(200, 1, 3)
        data = self.gz(recs[:90]) + self.gz(recs[90:])
        (r,) = self.readers(data, block=256)
        for _ in range(5):
            r.more()
        snap = r.snapshot()
        before = list(r.lines)
        while not r.done:
            r.more()
        full = list(r.lines)
        r.restore(snap)
        self.assertEqual(r.lines, before)
        while not r.done:
            r.more()
        self.assertEqual(r.lines, full)
        self.assertEqual(r.lines[1::4], [x[1] for x in recs])

    def test_stream_resumes_after_dropped_connections(self):
        import hashlib
        import io
        data = bytes(random.Random(6).randrange(256) for _ in range(5000))
        calls = []

        class Flaky(io.BytesIO):
            def __init__(self, payload, fail_after):
                super().__init__(payload)
                self.left = fail_after

            def read(self, n=-1):
                if self.left <= 0:
                    raise ConnectionResetError("dropped")
                self.left -= 1
                return super().read(n)

        def opener(url, offset):
            calls.append(offset)
            if len(calls) == 2:
                raise OSError("cannot connect")
            return Flaky(data[offset:], fail_after=3)

        st = stream_filter.Stream("u", len(data), opener=opener, wait=0.0)
        got = b"".join(st.chunks(block=700))
        self.assertEqual(got, data)
        self.assertEqual(st.md5.hexdigest(), hashlib.md5(data).hexdigest())
        self.assertGreaterEqual(st.resumed, 2)
        self.assertEqual(calls[0], 0)
        self.assertTrue(all(b > a for a, b in zip(calls, calls[2:])))


class Junctions(unittest.TestCase):
    """Reads made from a known circle and from the plain genome region."""

    def setUp(self):
        self.ref = random_dna(900, 11)
        self.b, self.e = 300, 414                # the circle is ref[300:414], 114 letters
        self.circle = self.ref[self.b:self.e]
        self.index = junctions.build_index(self.ref)

    def lay(self, read):
        got = junctions.lay(read, self.ref, self.index)
        self.assertIsNotNone(got)
        orient, segs, seq = got
        return orient, segs, junctions.jumps(seq, self.ref, segs), seq

    def test_plain_read_is_one_segment(self):
        read = self.ref[250:400]
        orient, segs, js, _ = self.lay(read)
        self.assertEqual((orient, segs, js), ("+", [(0, 150, 250, 0)], []))

    def test_antisense_read(self):
        orient, segs, _, _ = self.lay(junctions.revcomp(self.ref[250:400]))
        self.assertEqual((orient, segs), ("-", [(0, 150, 250, 0)]))

    def test_read_across_the_junction(self):
        turns = self.circle * 3
        for start in (30, 60, 100):          # at least 12 letters on each side
            read = turns[start:start + 100]
            _, segs, js, _ = self.lay(read)
            self.assertEqual(len(segs), 2, start)
            donor, acceptor, slack = js[0]
            self.assertEqual(donor - acceptor, 114)
            self.assertLessEqual(abs(donor - 414), 3)
            self.assertEqual(sum(r1 - r0 for r0, r1, _, _ in segs), 100)

    def test_junction_name_does_not_depend_on_read_start(self):
        turns = self.circle * 3
        names = set()
        for start in range(20, 100, 7):
            _, _, js, _ = self.lay(turns[start:start + 110])
            names.add(js[0][:2])
        self.assertEqual(len(names), 1)

    def test_more_than_one_turn_gives_three_segments(self):
        read = (self.circle * 3)[100:251]        # 151 letters on a 114-letter circle
        _, segs, js, _ = self.lay(read)
        self.assertEqual(len(segs), 3)
        self.assertEqual([d - a for d, a, _ in js], [114, 114])
        self.assertEqual(sum(r1 - r0 for r0, r1, _, _ in segs), 151)

    def test_read_into_the_flank_is_not_a_junction(self):
        read = self.ref[380:480]                 # runs past the end of the circle
        _, segs, js, _ = self.lay(read)
        self.assertEqual((segs, js), ([(0, 100, 380, 0)], []))

    def test_sequencing_error_does_not_split_a_read(self):
        read = list(self.ref[250:400])
        read[70] = "A" if read[70] != "A" else "C"
        _, segs, js, _ = self.lay("".join(read))
        self.assertEqual((len(segs), js), (1, []))
        self.assertEqual((segs[0][0], segs[0][1], segs[0][2]), (0, 150, 250))
        self.assertGreaterEqual(segs[0][3], 1)

    def test_error_next_to_the_junction(self):
        read = list((self.circle * 3)[60:170])   # junction after 54 letters
        read[50] = "A" if read[50] != "A" else "C"
        _, segs, js, _ = self.lay("".join(read))
        back = [j for j in js if j and j[0] - j[1] == 114]
        self.assertEqual(len(back), 1)
        self.assertEqual(sum(r1 - r0 for r0, r1, _, _ in segs), 110)

    def test_short_overhang_is_not_called(self):
        # 6 letters past the junction are too few to place: one segment, no jump
        _, segs, js, _ = self.lay((self.circle * 3)[20:120])
        self.assertEqual((len(segs), js), (1, []))

    def test_adapter_tail(self):
        read = (self.circle * 3)[60:160] + junctions.ADAPTER + random_dna(38, 3)
        _, segs, _, seq = self.lay(read)
        self.assertEqual(segs[-1][1], 100)
        self.assertTrue(junctions.adapter_tail(seq[segs[-1][1]:]))
        self.assertFalse(junctions.adapter_tail(random_dna(40, 8)))
        # the adapter's first letter can be laid on the reference
        self.assertTrue(junctions.adapter_tail("GATCGGAAGAGCGTCGTGTA"))
        self.assertTrue(junctions.adapter_tail("ATCGGAAGAGCGTC"))
        self.assertFalse(junctions.adapter_tail("GAT"))

    def test_jump_between_two_genes_is_told_from_a_self_join(self):
        # end of "gene 1" (ref 300-414) joined to the start of "gene 2" (ref 600-714)
        read = self.ref[364:414] + self.ref[600:650]
        _, segs, js, _ = self.lay(read)
        donor, acceptor, _ = js[0]
        self.assertGreater(acceptor, donor)      # a forward jump, not a back-jump
        self.assertLessEqual(abs(donor - 414), 3)

    def test_read_from_elsewhere_does_not_lay(self):
        self.assertIsNone(junctions.lay(random_dna(150, 77), self.ref, self.index))

    def test_shared_letters_are_reported_as_slack(self):
        ref = random_dna(300, 5) + "ACGTACGTAC" + random_dna(104, 6) + "ACGTACGTAC" + random_dna(300, 7)
        # circle = ref[310:424]: the 10 letters before its start equal its last 10
        index = junctions.build_index(ref)
        circle = ref[310:424]
        read = (circle * 2)[50:170]
        orient, segs, seq = junctions.lay(read, ref, index)
        donor, acceptor, slack = junctions.jumps(seq, ref, segs)[0]
        self.assertEqual(donor - acceptor, 114)
        self.assertGreaterEqual(slack, 10)


class JunctionStats(unittest.TestCase):
    def test_parse_round_trip(self):
        self.assertEqual(js_.parse_segments("0-54@367/0;54-151@307/1"), [(0, 54, 367), (54, 151, 307)])
        self.assertEqual(js_.parse_jumps("421>307~2;skip"), [(421, 307, 2), None])
        self.assertEqual(js_.parse_jumps(""), [])

    def row(self, segments, jumps, pair=0, mate="2", orientation="+"):
        return {"pair": pair, "mate": mate, "orientation": orientation,
                "segs": js_.parse_segments(segments), "jumps_": js_.parse_jumps(jumps),
                "sense": mate == "2" and orientation == "+"}

    def test_big_jumps_leave_out_indels_and_skips(self):
        r = self.row("0-40@381/0;40-60@307/0;60-100@328/0;100-151@700/0", "421>307~0;327>328~0;skip")
        self.assertEqual(js_.big_jumps(r), [(421, 307, 40, 20)])

    def test_find_circle_takes_the_commonest_end_to_start_jump(self):
        counts = {(421, 307): 500, (417, 304): 3, (609, 495): 40, (307, 88): 30, (307, 421): 9}
        self.assertEqual(js_.find_circle(counts, 300, 418)["donor"], 421)
        self.assertEqual(js_.find_circle(counts, 300, 418)["length"], 114)
        self.assertEqual(js_.find_circle(counts, 493, 612)["acceptor"], 495)
        self.assertIsNone(js_.find_circle(counts, 800, 900))
        self.assertIsNone(js_.find_circle({(307, 421): 9}, 300, 418))   # forward jump only

    def test_junction_kind(self):
        circles = [("g1", 307, 421), ("g2", 495, 609)]
        self.assertEqual(js_.junction_kind(421, 307, circles), "self:g1")
        self.assertEqual(js_.junction_kind(412, 298, circles), "self:g1")      # within 15
        self.assertEqual(js_.junction_kind(609, 495, circles), "self:g2")
        self.assertEqual(js_.junction_kind(421, 495, circles), "other:g1>g2")  # read-through spliced
        self.assertEqual(js_.junction_kind(609, 307, circles), "other:g2>g1")
        self.assertEqual(js_.junction_kind(307, 421, circles), "removed:g1")
        self.assertEqual(js_.junction_kind(307, 88, circles), "unplaced")
        self.assertEqual(js_.junction_kind(440, 307, circles), "elsewhere_to_start:g1")  # 19 from the end
        self.assertEqual(js_.junction_kind(421, 88, circles), "end_elsewhere:g1")
        self.assertEqual(js_.junction_kind(200, 100, circles), "unplaced")

    def test_position_at(self):
        pos = {300: 28, 301: 29, 302: 150}
        self.assertEqual(js_.position_at(pos, 301), "29")
        self.assertEqual(js_.position_at(pos, 302), "30")       # 150 is position 30 of copy 2
        self.assertEqual(js_.position_at(pos, 305), "~33")
        self.assertEqual(js_.position_at(pos, 298), "~26")
        self.assertEqual(js_.position_at({}, 5), "")

    def test_crosses_needs_margin_on_both_sides(self):
        segs = [(0, 60, 340)]                      # covers ref 340..399
        self.assertTrue(js_.crosses(segs, 370))
        self.assertTrue(js_.crosses(segs, 352))    # 12 before, 48 after
        self.assertFalse(js_.crosses(segs, 351))   # 11 before
        self.assertFalse(js_.crosses(segs, 389))   # 11 after
        # two segments that meet at the site do not cross it
        self.assertFalse(js_.crosses([(0, 30, 340), (30, 60, 370 - 114)], 370))
        # a read that comes in over the circle's junction (421>307) and passes
        # a site 15 letters later has all its earlier letters before the site
        segs = [(0, 40, 381), (40, 100, 307)]
        self.assertTrue(js_.crosses(segs, 322, 20))
        self.assertFalse(js_.crosses(segs, 322, 60))    # 55 before, 45 after
        self.assertFalse(js_.crosses(segs, 307, 5))     # the junction itself is no site

    def test_junction_margins_count_the_whole_read(self):
        r = self.row("0-10@411/0;10-124@307/0;124-151@307/0", "421>307~0;421>307~0")
        self.assertEqual(js_.junction_margins(r), [(421, 307, 10, 141), (421, 307, 124, 27)])
        self.assertEqual(js_.big_jumps(r), [(421, 307, 10, 114), (421, 307, 114, 27)])

    def test_junction_margins_leave_out_shared_letters(self):
        # the 6 letters before the jump fit on either side of it: the first
        # segment ends 6 letters past the named donor
        r = self.row("0-30@397/0;30-90@307/0", "421>301~6")
        self.assertEqual(js_.junction_margins(r), [(421, 301, 24, 60)])

    def test_other_gene_rows(self):
        # two genes of 114 letters whose first 14 letters are the same
        start = "TCATTTCGCACCCA"
        g1, g2 = start + random_dna(100, 1), start + random_dna(100, 2)
        ref = random_dna(307, 3) + g1 + random_dna(74, 4) + g2 + random_dna(300, 5)
        circles = [("g1", 307, 421), ("g2", 495, 609)]
        rows = [
            # end of g1, 13 letters that both genes start with, read ends
            self.row("0-100@321/0;100-113@495/0", "421>495~0", pair=1),
            # end of g1, 40 letters of g2, then g1 again
            self.row("0-80@341/0;80-120@495/0;120-151@347/0", "421>495~0;535>347~0", pair=2),
            # end of g1, then g2 to the end of the read
            self.row("0-100@321/0;100-151@495/0", "421>495~0", pair=3),
            # an ordinary end-to-own-start read is not counted
            self.row("0-100@321/0;100-151@307/0", "421>307~0", pair=4),
        ]
        self.assertEqual(js_.other_gene_rows(rows, circles, ref),
                         [["g1", "g2", 3, 3, 1, 0, 2, 51, 1, 1, 0]])
        # 13 shared letters and two more that fit g2 only, before an adapter tail
        k = next(i for i in range(14, 30) if g1[i] != g2[i])
        r = self.row(f"0-100@321/0;100-{100 + k + 1}@495/0", "421>495~0", pair=5)
        r["tail_adapter"] = "1"
        self.assertEqual(js_.other_gene_rows([r], circles, ref)[0][4:7],
                         [0, 1, 0] if k <= 15 else [0, 0, 1])

    def test_pooled_copies(self):
        row = lambda g, reach, joined: ["R", g, "annotated", 1, 2, 3, 50, reach, joined,
                                         "0", "yes", 40, 0, 1]
        got = js_.pooled_copies([row("MC2_5S_1", 100, 1), row("MC2_5S_2", 20, 0),
                                 row("HC1_SRP_1", 9, 0)])
        self.assertEqual(len(got), 1)
        self.assertEqual(got[0][1], "MC2_5S (all copies)")
        self.assertEqual(got[0][6:11], [100, 120, 1, "0.0083", "yes"])
        self.assertEqual(got[0][11:], [80, 0, 2])

    def test_filter_problems(self):
        good = {"complete_run": True, "md5_matches_archive": [True, True],
                "pairs_read": 10, "pairs_expected": 10}
        self.assertEqual(js_.filter_problems(good), [])
        self.assertEqual(js_.filter_problems(dict(good, md5_matches_archive=[True, False])),
                         ["checksum mismatch"])
        self.assertEqual(js_.filter_problems(dict(good, pairs_read=9)),
                         ["read count differs from the archive's"])
        self.assertEqual(js_.filter_problems(dict(good, complete_run=False))[0], "not a complete run")

    def test_letters_inside_counts_laps(self):
        # a read that goes round a 114-letter circle (ref 307..420) 1.3 times
        segs = [(0, 20, 401), (20, 134, 307), (134, 151, 307)]
        self.assertEqual(js_.letters_inside(segs, 307, 421), 151)
        self.assertEqual(js_.letters_inside([(0, 50, 280)], 307, 421), 23)

    def test_expressed_interval(self):
        cover = {p: 100 for p in range(400, 700)}
        cover.update({p: 5 for p in range(300, 400)})
        self.assertEqual(js_.expressed_interval(cover), (400, 700))
        self.assertIsNone(js_.expressed_interval({}))

    def test_letter_positions(self):
        hit = {"hmm_from": 10, "hmm_text": "acg.ta", "target_text": "AC-TTA"}
        self.assertEqual(js_.letter_positions(hit), [10, 11, None, 13, 14])

    def test_gene_sites_on_a_planted_permuted_gene(self):
        g = permute(3, 47)
        ref = random_dna(300, 1) + g + random_dna(300, 2)
        sites = js_.gene_sites(ref, 300, 300 + len(g), HMM2)
        k = len(g) - cut_index(3, 47)             # letters of the 3' part
        self.assertLessEqual(abs(sites["closing"] - (300 + k)), 3)
        # position 50 lies 3 letters into the gene (it starts at position 47)
        self.assertLessEqual(abs(sites["gaa"] - 303), 4)
        self.assertEqual(sites["position_of"][sites["closing"]] > L, True)

    def test_gene_sites_when_the_gene_starts_after_position_50(self):
        # break at 65: position 50 comes in the second part of the gene
        g = permute(3, 65)
        ref = random_dna(300, 1) + g + random_dna(300, 2)
        sites = js_.gene_sites(ref, 300, 300 + len(g), HMM2)
        k = len(g) - cut_index(3, 65)
        self.assertLessEqual(abs(sites["closing"] - (300 + k)), 3)
        self.assertLessEqual(abs(sites["gaa"] - (300 + k + cut_index(3, 50))), 4)

    def test_gene_sites_needs_both_sites(self):
        g = gene(3)[cut_index(3, 60):]              # only the 3' part of a gene
        ref = random_dna(300, 1) + g + random_dna(300, 2)
        self.assertIsNone(js_.gene_sites(ref, 300, 300 + len(g), HMM2))



class JunctionInGenome(unittest.TestCase):
    def test_words_and_occurrences(self):
        circle = "AAAACCCCGGGGTTTTACGTACGTAGCTAGCTTTGGCCAA"
        junction, inside = junction_in_genome.words(circle, 4)
        self.assertEqual(junction, "CCAA" + "AAAA")
        self.assertEqual(inside, circle[16:24])
        # the junction word is found on either strand, and every place counts
        contigs = [("c1", "TTT" + junction + "GGG" + fives.revcomp(junction) + "T"),
                   ("c2", "ACGT" * 5)]
        self.assertEqual(junction_in_genome.occurrences(junction, contigs), 2)
        # a linear copy of the circle holds the inside word, not the junction
        self.assertEqual(junction_in_genome.occurrences(junction, [("c", circle)]), 0)
        self.assertEqual(junction_in_genome.occurrences(inside, [("c", circle)]), 1)
        # a word that reads the same on both strands is counted once per place
        self.assertEqual(junction_in_genome.occurrences("ACGT", [("c", "TTACGTTT")]), 1)


if __name__ == "__main__":
    unittest.main(verbosity=1)
