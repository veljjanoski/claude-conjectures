"""Second implementation of the insert rule in ../SPEC.md (steps 1-6).

Usage:
  python -I second.py --list LIST.tsv --genomes GENOME_DIR --ref REF.faa
                      --tblastn TBLASTN_EXE --out OUT_DIR
                      [--batch 25] [--limit N]

Writes OUT_DIR/loci.tsv and OUT_DIR/totals.tsv.  Finished genomes are stored
in OUT_DIR/per_genome/ and skipped on a rerun; temporary files go to
OUT_DIR/tmp/.  One tblastn process runs at a time.
"""
import argparse
import glob
import gzip
import os
import subprocess
import sys
import time

import numpy as np

MIN_STEM = 9
MAX_SPAN = 60
FLANK = 600
MAX_INNER = 43          # inner-pair distance; a longer loop can never give a 9-pair stem
MIN_BITS10 = 200        # bit scores are held in tenths
COLUMNS = ("genome contig hairpin_start hairpin_end stem gc protein strand "
           "insert bits_left bits_right gap_aa frame").split()

CODE = np.full(256, 4, dtype=np.int8)
for _i, _ch in enumerate("ACGT"):
    CODE[ord(_ch)] = _i

# genetic code 11, codons in TCAG order
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TABLE = {x + y + z: AMINO[16 * i + 4 * j + k]
         for i, x in enumerate("TCAG")
         for j, y in enumerate("TCAG")
         for k, z in enumerate("TCAG")}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def translate(dna):
    return "".join(TABLE.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def revcomp(dna):
    return dna.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, parts = None, []
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
    if name is not None:
        yield name, "".join(parts).upper()


def find_hairpins(seq):
    """Return sorted (a, b, stem, gc) with a, b 1-based inclusive."""
    n = len(seq)
    c = CODE[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]
    top = MAX_INNER + 2 * (MIN_STEM - 1)
    pairs = [None] * (top + 1)      # pairs[d][i]: letters i and i+d pair
    for d in range(1, top + 1):
        pairs[d] = (c[:n - d] + c[d:]) == 3 if d < n else np.zeros(0, dtype=bool)

    def can_pair(i, j):
        return int(c[i]) + int(c[j]) == 3

    found = {}
    last = MIN_STEM - 1
    for g in range(1, MAX_INNER + 1):
        outer = g + 2 * last
        if outer >= n:
            continue
        # seed[x]: the innermost left letter is x + last
        length = n - outer
        seed = pairs[g][last:last + length].copy()
        for k in range(1, MIN_STEM):
            seed &= pairs[g + 2 * k][last - k:last - k + length]
        for x in np.nonzero(seed)[0]:
            i = int(x) + last
            j = i + g
            if i + 1 < j - 1 and can_pair(i + 1, j - 1):
                continue            # not the innermost pair of its run
            r = MIN_STEM
            while i - r >= 0 and j + r < n and can_pair(i - r, j + r):
                r += 1
            a, b = i - r + 1, j + r - 1
            span = b - a + 1
            s = min(r, (span - 3) // 2)
            if s < MIN_STEM:
                continue
            if span > MAX_SPAN:
                t = (span - MAX_SPAN + 1) // 2
                a, b, s = a + t, b - t, s - t
                if s < MIN_STEM:
                    continue
            gc = sum(1 for k in range(s) if c[a + k] in (1, 2))
            if 2 * gc >= s:
                found.setdefault((a + 1, b + 1), (s, gc))
    return sorted((a, b, s, gc) for (a, b), (s, gc) in found.items())


def best_pair(left_hits, right_hits):
    """Hits: (protein, bits10, qstart, qend, strand, left_end, right_end).

    Returns (L, R, insert, gap_aa) of the best qualifying pair, or None.
    """
    by_key = {}
    for hit in right_hits:
        if hit[1] >= MIN_BITS10:
            by_key.setdefault((hit[0], hit[4]), []).append(hit)
    best, best_key = None, None
    for L in left_hits:
        if L[1] < MIN_BITS10:
            continue
        for R in by_key.get((L[0], L[4]), ()):
            if L[4] == "+":
                if not (R[2] > L[2] and R[3] > L[3]):
                    continue
                gap_aa = R[2] - L[3] - 1
            else:
                if not (L[2] > R[2] and L[3] > R[3]):
                    continue
                gap_aa = L[2] - R[3] - 1
            gap_dna = R[5] - L[6] - 1
            insert = gap_dna - 3 * gap_aa
            if not (38 <= insert <= 60 and -10 <= gap_aa <= 10):
                continue
            # largest sum, then left hit ending furthest left; the rest of the
            # key only makes remaining ties deterministic
            key = (-(L[1] + R[1]), L[6], R[5], L[0], L[4], L, R)
            if best_key is None or key < best_key:
                best, best_key = (L, R, insert, gap_aa), key
    return best


def select_loci(candidates):
    """candidates: (contig, a, b, stem, gc, pair).  Greedy non-overlap."""
    order = sorted(candidates, key=lambda x: (-x[3], -(x[5][0][1] + x[5][1][1]),
                                              x[0], x[1], x[2]))
    kept, taken = [], {}
    for cand in order:
        L, R = cand[5][0], cand[5][1]
        lo, hi = L[6], R[5]
        spans = taken.setdefault((cand[0], L[0]), [])
        if any(lo <= h and l <= hi for l, h in spans):
            continue
        spans.append((lo, hi))
        kept.append(cand)
    return kept


def frame_label(seq, pair):
    L, R, insert = pair[0], pair[1], pair[2]
    if insert % 3:
        return "shift"
    dna = seq[L[6]:R[5] - 1]        # strictly between, 1-based positions
    if L[4] == "-":
        dna = revcomp(dna)
    return "stop" if "*" in translate(dna) else "open"


def run_batch(accessions, args, tmp):
    fasta = os.path.join(tmp, "flanks.fna")
    hits_path = os.path.join(tmp, "hits.tsv")
    genomes = {}
    flanks = {}                     # name -> first contig position
    n_flanks = 0
    with open(fasta, "w", newline="\n") as out:
        for gi, acc in enumerate(accessions):
            files = glob.glob(os.path.join(args.genomes, acc, "*_genomic.fna.gz"))
            if len(files) != 1:
                raise SystemExit("%s: expected one genome file, found %d" % (acc, len(files)))
            contigs, hairpins = {}, []
            for name, seq in read_fasta(files[0]):
                if name in contigs:
                    raise SystemExit("%s: duplicate contig %s" % (acc, name))
                contigs[name] = seq
                for a, b, s, gc in find_hairpins(seq):
                    names = []
                    for start, end in ((max(1, a - FLANK), a - 1),
                                       (b + 1, min(len(seq), b + FLANK))):
                        if end - start + 1 < 3:
                            names.append(None)
                            continue
                        n_flanks += 1
                        flank = "f%d" % n_flanks
                        flanks[flank] = start
                        out.write(">%s\n%s\n" % (flank, seq[start - 1:end]))
                        names.append(flank)
                    hairpins.append((name, a, b, s, gc, names[0], names[1]))
            genomes[acc] = (contigs, hairpins)

    hits = {}
    if n_flanks:
        with open(hits_path, "w") as out:
            subprocess.run([os.path.abspath(args.tblastn), "-query", args.ref, "-subject", fasta,
                            "-db_gencode", "11", "-max_target_seqs", "1000000",
                            "-searchsp", "1000000",
                            "-outfmt", "6 qseqid sseqid bitscore qstart qend sstart send"],
                           stdout=out, check=True)
        with open(hits_path) as handle:
            for line in handle:
                q, sid, bits, qs, qe, ss, se = line.rstrip("\n").split("\t")
                bits10 = int(round(float(bits) * 10))
                if bits10 < MIN_BITS10:
                    continue
                first = flanks[sid]     # KeyError if tblastn renamed a subject
                ss, se = int(ss), int(se)
                hits.setdefault(sid, []).append(
                    (q, bits10, int(qs), int(qe), "+" if ss <= se else "-",
                     first + min(ss, se) - 1, first + max(ss, se) - 1))

    for acc, (contigs, hairpins) in genomes.items():
        candidates = []
        for name, a, b, s, gc, lf, rf in hairpins:
            pair = best_pair(hits.get(lf, ()), hits.get(rf, ()))
            if pair:
                candidates.append((name, a, b, s, gc, pair))
        kept = sorted(select_loci(candidates), key=lambda x: (x[0], x[1], x[2]))
        path = os.path.join(args.out, "per_genome", acc + ".tsv")
        with open(path + ".part", "w", newline="\n") as out:
            for name, a, b, s, gc, pair in kept:
                L, R, insert, gap_aa = pair
                row = [acc, name, a, b, s, gc, L[0], L[4], insert,
                       "%.1f" % (L[1] / 10), "%.1f" % (R[1] / 10), gap_aa,
                       frame_label(contigs[name], pair)]
                out.write("\t".join(map(str, row)) + "\n")
        os.replace(path + ".part", path)


def write_outputs(accessions, is_rep, out_dir):
    rows = []
    for acc in accessions:
        with open(os.path.join(out_dir, "per_genome", acc + ".tsv")) as handle:
            rows.extend(line.rstrip("\n").split("\t") for line in handle)
    with open(os.path.join(out_dir, "loci.tsv"), "w", newline="\n") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            out.write("\t".join(row) + "\n")
    with open(os.path.join(out_dir, "totals.tsv"), "w", newline="\n") as out:
        out.write("set\tframes\tgenomes_searched\tinserts\tgenomes_with_insert\n")
        for set_name, members in (("all", set(accessions)),
                                  ("representatives", {a for a in accessions if is_rep[a]})):
            for frames, wanted in (("with_open", {"shift", "stop", "open"}),
                                   ("without_open", {"shift", "stop"})):
                chosen = [r for r in rows if r[0] in members and r[12] in wanted]
                line = "%s\t%s\t%d\t%d\t%d" % (set_name, frames, len(members), len(chosen),
                                               len({r[0] for r in chosen}))
                out.write(line + "\n")
                print(line)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("list", "genomes", "ref", "tblastn", "out"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--batch", type=int, default=25)
    parser.add_argument("--limit", type=int, default=0)
    args = parser.parse_args()

    with open(args.list) as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        table = [dict(zip(header, line.rstrip("\r\n").split("\t")))
                 for line in handle if line.strip()]
    accessions = [row["accession"] for row in table]
    is_rep = {row["accession"]: row["is_rep"] == "1" for row in table}
    if args.limit:
        accessions = accessions[:args.limit]

    done_dir = os.path.join(args.out, "per_genome")
    tmp = os.path.join(args.out, "tmp")
    os.makedirs(done_dir, exist_ok=True)
    os.makedirs(tmp, exist_ok=True)
    todo = [a for a in accessions
            if not os.path.exists(os.path.join(done_dir, a + ".tsv"))]
    print("genomes: %d, to do: %d" % (len(accessions), len(todo)), flush=True)
    start = time.time()
    for i in range(0, len(todo), args.batch):
        run_batch(todo[i:i + args.batch], args, tmp)
        print("%d/%d  %.0fs" % (min(i + args.batch, len(todo)), len(todo),
                                time.time() - start), flush=True)
    write_outputs(accessions, is_rep, args.out)


if __name__ == "__main__":
    sys.exit(main())
