"""Tests for recount.py.  Run with:  python -I test_recount.py"""
import csv
import gzip
import os
import random
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import recount  # noqa: E402

PROFILE = os.path.join(HERE, os.pardir, "results", "profiles", "asgard.hmm")
SCRATCH = os.path.join(HERE, os.pardir, "data", "recount_trial")


def random_dna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


@unittest.skipUnless(os.path.exists(PROFILE),
                     "profile results/profiles/asgard.hmm is missing")
class GenomeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.hmm = recount.load_profile(PROFILE)
        cls.gene = cls.hmm.consensus.upper().replace("U", "T")

    def analyse(self, core, strand="+", seed=1):
        rng = random.Random(seed)
        seq = random_dna(rng, 400) + core + random_dna(rng, 400)
        if strand == "-":
            seq = recount.revcomp(seq)
        return recount.analyse(self.hmm, [("c", recount.clean(seq))])[1]

    def test_ordinary(self):
        for strand in "+-":
            loci = self.analyse(self.gene, strand)
            self.assertEqual(recount.genome_call(loci), "ordinary")
            self.assertEqual(len(loci), 1)
            self.assertEqual(loci[0]["strand"], strand)

    def test_permuted(self):
        for p in (30, 47, 65):
            rotated = self.gene[p - 1:] + self.gene[:p - 1]
            for strand in "+-":
                with self.subTest(p=p, strand=strand):
                    loci = self.analyse(rotated, strand)
                    self.assertEqual(recount.genome_call(loci), "permuted")
                    self.assertEqual(len(loci), 1)
                    self.assertEqual(loci[0]["strand"], strand)
                    self.assertAlmostEqual(loci[0]["break"], p, delta=3)

    def test_two_ordinary_in_a_row(self):
        for strand in "+-":
            loci = self.analyse(self.gene + self.gene, strand)
            self.assertEqual(recount.genome_call(loci), "ordinary")
            self.assertEqual(len(loci), 2)


class JunctionTests(unittest.TestCase):
    def run_reads(self, reads, strand):
        """reads are given along the RNA-sense sequence."""
        rng = random.Random(5)
        rna = random_dna(rng, 300) + random_dna(rng, 120) + random_dna(rng, 300)
        contig = rna if strand == "+" else recount.revcomp(rna)
        gene = (300, 420) if strand == "+" else (len(rna) - 420, len(rna) - 300)
        os.makedirs(SCRATCH, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=SCRATCH) as tmp:
            folder = os.path.join(tmp, "genomes", "X")
            os.makedirs(folder)
            with gzip.open(os.path.join(folder, "X_genomic.fna.gz"), "wt") as h:
                h.write(">c\n" + contig + "\n")
            targets = os.path.join(tmp, "targets.tsv")
            recount.write_tsv(
                targets,
                ["name", "kind", "accession", "contig", "region_start",
                 "region_end", "gene_start", "gene_end", "strand", "source"],
                [("t", "5S", "X", "c", 0, len(rna), gene[0], gene[1], strand,
                  "test")])
            fastq = os.path.join(tmp, "r.fastq.gz")
            with gzip.open(fastq, "wt") as h:
                for i, read in enumerate(reads(rna)):
                    h.write("@%d x\n%s\n+\n%s\n" % (i // 2, read, "I" * len(read)))
            out = os.path.join(tmp, "out.tsv")
            recount.run_junctions(fastq, targets, tmp, out)
            with open(out, newline="") as h:
                return list(csv.DictReader(h, delimiter="\t"))

    def test_junction_counted_on_either_strand(self):
        def reads(rna):
            joined = rna[380:420] + rna[300:340]
            unrelated = rna[:80]
            # read 1 reverse-complemented and read 2 as written are sense
            return [recount.revcomp(joined), unrelated,
                    unrelated, joined,
                    joined, unrelated]
        for strand in "+-":
            rows = self.run_reads(reads, strand)
            self.assertTrue(rows)
            top = rows[0]
            self.assertEqual((top["reads"], top["pairs"], top["sense_reads"],
                              top["antisense_reads"]), ("3", "3", "2", "1"))
            self.assertEqual(top["kind"], "own_start")
            self.assertEqual(int(top["length"]), 120)

    def test_read_through_is_not_counted(self):
        def reads(rna):
            return [rna[250:470], recount.revcomp(rna[250:470])]
        for strand in "+-":
            self.assertEqual(self.run_reads(reads, strand), [])


if __name__ == "__main__":
    unittest.main()
