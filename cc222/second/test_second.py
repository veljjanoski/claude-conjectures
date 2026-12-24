"""Hand-made checks for second.py.
Usage: python -I test_second.py [REF.faa TBLASTN_EXE WORK_DIR]
(with the three arguments a planted genome is also run through tblastn)."""
import os
import random
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import second as s

ARM12 = "GCCAGTCGGACG"
PAD = "A" * 20


def hp(arm, loop="AAAAA", pad=PAD):
    return pad + arm + loop + s.revcomp(arm) + pad


def brute(seq):
    """Step 1 literally, over every (a, b)."""
    n, found = len(seq), {}

    def pr(i, j):
        return 0 <= i < n and 0 <= j < n and seq[i] + seq[j] in ("AT", "TA", "CG", "GC")

    for a in range(n):
        for b in range(a + 1, n):
            if not pr(a, b) or pr(a - 1, b + 1):
                continue
            r = 1
            while pr(a + r, b - r) and a + r < b - r:
                r += 1
            x, y, st = a, b, min(r, (b - a + 1 - 3) // 2)
            if st < 9:
                continue
            span = y - x + 1
            if span > 60:
                t = (span - 60 + 1) // 2
                x, y, st = x + t, y - t, st - t
                if st < 9:
                    continue
            gc = sum(seq[x + k] in "GC" for k in range(st))
            if 2 * gc >= st:
                found[(x + 1, y + 1)] = (st, gc)
    return sorted((a, b, st, gc) for (a, b), (st, gc) in found.items())


# perfect 12-pair stem, 5-letter loop: once, right ends
assert s.find_hairpins(hp(ARM12)) == [(21, 49, 12, 9)], s.find_hairpins(hp(ARM12))
# stem of 8 is not a hairpin
assert s.find_hairpins(hp(ARM12[:8])) == []
# span over 60: 30 pairs + 10 loop = span 70, 5 pairs dropped outside
rng = random.Random(1)
arm30 = "".join(rng.choice("GGCCAT") for _ in range(30))
got = s.find_hairpins(hp(arm30, "A" * 10))
assert (26, 85, 25, sum(x in "GC" for x in arm30[5:])) in got, got
assert got == brute(hp(arm30, "A" * 10))
# N in the stem breaks pairing
assert s.find_hairpins(hp(ARM12).replace(ARM12, ARM12[:5] + "N" + ARM12[6:])) == []
# the finder agrees with a literal all-(a,b) search on random sequences
total = 0
for seed in range(300):
    rng = random.Random(seed)
    arm = "".join(rng.choice("GCGCATN" if seed % 10 == 0 else "GCGCAT")
                  for _ in range(rng.randint(8, 45)))
    loop = "".join(rng.choice("ACGT") for _ in range(rng.choice([0, 1, 2, 3, 5, 20, 41, 42, 43, 50])))
    mate = s.revcomp(arm).replace("N", "A")
    seq = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 30))) + arm + loop + mate
    if seed % 3 == 0:
        seq = "".join(rng.choice("GC") for _ in range(120))
    a, b = s.find_hairpins(seq), brute(seq)
    assert a == b, (seed, a, b)
    total += len(a)
assert total > 100

# pairing arithmetic.  hit: protein, bits*10, qstart, qend, strand, left, right
L = ("p", 300, 10, 50, "+", 100, 222)
R = ("p", 250, 56, 90, "+", 279, 383)
pair = s.best_pair([L], [R])
# gap_dna 279-222-1 = 56, gap_aa 5, insert 41
assert pair[2:] == (41, 5), pair
assert s.best_pair([R[:4] + ("+",) + L[5:]], [L[:4] + ("+",) + R[5:]]) is None
Lm = ("p", 300, 56, 90, "-", 100, 222)
Rm = ("p", 250, 10, 50, "-", 279, 383)
assert s.best_pair([Lm], [Rm])[2:] == (41, 5)
assert s.best_pair([("p", 300, 10, 50, "-", 100, 222)], [("p", 250, 56, 90, "-", 279, 383)]) is None
assert s.best_pair([L], [R[:1] + (199,) + R[2:]]) is None
assert s.best_pair([L], [("q",) + R[1:]]) is None
assert s.best_pair([L], [Rm]) is None
# tie on the bit sum: the left hit ending furthest left wins
L2 = L[:6] + (219,)
assert s.best_pair([L, L2], [R])[0] == L2

# frame labels
seq = "C" * 10 + "ATG" * 13 + "TAA" + "C" * 10
mk = lambda strand, ins: (("p", 0, 0, 0, strand, 1, 10), ("p", 0, 0, 0, strand, 53, 60), ins, 0)
assert s.frame_label(seq, mk("+", 42)) == "stop"
assert s.frame_label(seq, mk("-", 42)) == "open"
assert s.frame_label(seq, mk("+", 41)) == "shift"

print("all checks passed (%d hairpins compared with the literal search)" % total)


def end_to_end(ref, tblastn, work):
    """Plant a 45-letter hairpin element in a back-translated reference protein
    (both strands) and check that the whole pipeline reports it."""
    import argparse
    import gzip
    prot = dict(s.read_fasta(ref))["g0002"].rstrip("*")
    first = {}
    for codon, aa in s.TABLE.items():
        first.setdefault(aa, codon)
    gene = [first[a] for a in prot]
    element = "TAA" + "GCCAGTCGGACG" + "AAAAA" + s.revcomp("GCCAGTCGGACG") + "TAA"
    element += "A" * (45 - len(element))
    dna = "".join(gene[:150]) + element + "".join(gene[150:])
    os.makedirs(os.path.join(work, "genomes", "PLANT"), exist_ok=True)
    os.makedirs(os.path.join(work, "per_genome"), exist_ok=True)
    with gzip.open(os.path.join(work, "genomes", "PLANT", "p_genomic.fna.gz"), "wt") as h:
        h.write(">fwd\n%s\n>rev\n%s\n" % (dna, s.revcomp(dna)))
    args = argparse.Namespace(genomes=os.path.join(work, "genomes"), ref=ref,
                              tblastn=tblastn, out=work)
    s.run_batch(["PLANT"], args, work)
    with open(os.path.join(work, "per_genome", "PLANT.tsv")) as h:
        rows = [line.rstrip("\n").split("\t") for line in h]
    for row in rows:
        print(row)
    assert [(r[1], r[6], r[7]) for r in rows] == [("fwd", "g0002", "+"), ("rev", "g0002", "-")]
    print("end-to-end planted check passed")


if len(sys.argv) == 4:
    end_to_end(*sys.argv[1:])
