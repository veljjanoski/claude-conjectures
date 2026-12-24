"""Independent count of ordinary and permuted 5S genes, and of junction words.

Written from recount_spec.md only.

    python -I recount.py genomes LIST.tsv DATA_DIR PROFILE.hmm OUT.tsv [WORKERS]
    python -I recount.py junctions KEPT.fastq.gz TARGETS.tsv DATA_DIR OUT.tsv
"""
import csv
import glob
import gzip
import multiprocessing
import os
import re
import sys

import pyhmmer

ANCHOR_EVALUE = 0.05
LATE_START = 12      # late start: first > 12
EARLY_END = 109      # early end: last < 109
SLACK = 8
MIN_N = 4
MIN_PART = 8         # moved letters and anchor letters, profile positions each
MIN_FIRST_PIECE = 40
MIN_SECOND_PIECE = 8
HEAD_END = 19
MIN_BITS = 25.0
MIN_GAIN = 3.0
NEIGHBOUR_PERCENT = 80

WORD_HALF = 15
WINDOW = 15
NEIGHBOUR_GAP = 500

ALPHABET = pyhmmer.easel.Alphabet.dna()
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
NOT_ACGT = re.compile("[^ACGT]")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def clean(seq):
    return NOT_ACGT.sub("N", seq.upper())


def read_fasta(path):
    """Return a list of (name, cleaned sequence) from a gzipped FASTA file."""
    contigs = []
    name, parts = None, []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    contigs.append((name, clean("".join(parts))))
                words = line[1:].split()
                name, parts = (words[0] if words else ""), []
            else:
                parts.append(line.strip())
    if name is not None:
        contigs.append((name, clean("".join(parts))))
    return contigs


def genome_path(data_dir, accession):
    pattern = os.path.join(glob.escape(os.path.join(data_dir, "genomes", accession)),
                           "*_genomic.fna.gz")
    found = sorted(glob.glob(pattern))
    return found[0] if found else None


def load_profile(path):
    with pyhmmer.plan7.HMMFile(path) as handle:
        return handle.read()


# ---------------------------------------------------------------- searching

def search(hmm, sequences, **options):
    """nhmmer over a list of strings. Yields (sequence index, hit)."""
    block = pyhmmer.easel.DigitalSequenceBlock(ALPHABET, [
        pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=s).digitize(ALPHABET)
        for i, s in enumerate(sequences) if s])
    if len(block) == 0:
        return
    for top in pyhmmer.hmmer.nhmmer(hmm, block, cpus=1, **options):
        for hit in top:
            if hit.reported:
                yield int(hit.name), hit


def aligned_pairs(alignment):
    """List of (profile position, 0-based offset in the aligned target letters)."""
    pairs = []
    position = alignment.hmm_from
    offset = 0
    for h, t in zip(alignment.hmm_sequence, alignment.target_sequence):
        in_profile = h != "."
        in_target = t != "-"
        if in_profile and in_target:
            pairs.append((position, offset))
        position += in_profile
        offset += in_target
    return pairs


def find_anchors(hmm, contigs):
    anchors = []
    for index, hit in search(hmm, [seq for _, seq in contigs]):
        if hit.evalue > ANCHOR_EVALUE:
            continue
        ali = hit.best_domain.alignment
        a, b = ali.target_from, ali.target_to
        anchors.append({
            "contig": index,
            "strand": "+" if a <= b else "-",
            "start": min(a, b) - 1,
            "end": max(a, b),
            "bits": hit.score,
            "first": ali.hmm_from,
            "last": ali.hmm_to,
            "positions": {p for p, _ in aligned_pairs(ali)},
        })
    anchors.sort(key=lambda x: (x["contig"], x["start"], x["strand"]))
    return anchors


# ----------------------------------------------------------------- rotation

def flank(seq, anchor, n, after):
    """Plus-strand interval of up to n letters after/before the anchor,
    'after' and 'before' being meant in the orientation of the gene."""
    if after == (anchor["strand"] == "+"):
        return anchor["end"], min(len(seq), anchor["end"] + n)
    return max(0, anchor["start"] - n), anchor["start"]


def oriented(seq, start, end, strand):
    piece = seq[start:end]
    return piece if strand == "+" else revcomp(piece)


def overlap(a_start, a_end, b_start, b_end):
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def is_neighbour_copy(anchor, anchors, start, end):
    """Do the moved letters [start, end) belong to a second complete gene?
    'Belong to' is read as: at least half of them lie inside that anchor."""
    size = len(anchor["positions"])
    for other in anchors:
        if other is anchor or other["contig"] != anchor["contig"]:
            continue
        if other["strand"] != anchor["strand"]:
            continue
        if 2 * overlap(start, end, other["start"], other["end"]) < end - start:
            continue
        if (100 * len(other["positions"]) >= NEIGHBOUR_PERCENT * size
                and 100 * len(other["positions"] & anchor["positions"])
                >= NEIGHBOUR_PERCENT * size):
            return True
    return False


def rotations(seq, anchor, anchors):
    """All rotated sequences to be tried for one anchor."""
    body = oriented(seq, anchor["start"], anchor["end"], anchor["strand"])
    cases = []
    if anchor["first"] > LATE_START:
        head = sum(1 for p in anchor["positions"] if p <= HEAD_END)
        # guard: the anchor has its own start
        if head < MIN_SECOND_PIECE:
            cases.append((True, anchor["first"] - 1))
    if anchor["last"] < EARLY_END:
        cases.append((False, 120 - anchor["last"]))
    out = []
    for late, missing in cases:
        used = set()
        for wanted in range(max(MIN_N, missing - SLACK), missing + SLACK + 1):
            start, end = flank(seq, anchor, wanted, late)
            n = end - start
            if n == 0 or n in used:
                continue
            used.add(n)
            if is_neighbour_copy(anchor, anchors, start, end):
                continue
            moved = oriented(seq, start, end, anchor["strand"])
            out.append({
                "late": late, "n": n,
                "start": min(start, anchor["start"]),
                "end": max(end, anchor["end"]),
                "cut": n if late else len(body),  # length of the left part
                "seq": moved + body if late else body + moved,
            })
    return out


def support(rotation, pairs, bits, anchor_bits):
    """Apply the four conditions to the best hit of a rotated sequence.
    pairs are (profile position, index in the rotated sequence). Returns the
    profile position at which the genome's first piece begins, or None."""
    cut = rotation["cut"]
    left = [p for p, i in pairs if i < cut]
    right = [p for p, i in pairs if i >= cut]
    # left of the rotated sequence is the 5' part of the RNA, which is the
    # genome's second piece; right is the genome's first piece.
    moved, body = (left, right) if rotation["late"] else (right, left)
    if len(moved) < MIN_PART or len(body) < MIN_PART:
        return None
    if len(right) < MIN_FIRST_PIECE:
        return None
    if sum(1 for p in left if p <= HEAD_END) < MIN_SECOND_PIECE:
        return None
    if bits < MIN_BITS or bits < anchor_bits + MIN_GAIN:
        return None
    return min(right)


def best_rotation(hmm, seq, anchor, anchors):
    tried = rotations(seq, anchor, anchors)
    if not tried:
        return None
    best = {}
    # Short sequences: speed filters off and database size fixed.
    for index, hit in search(hmm, [r["seq"] for r in tried], strand="watson",
                             F1=1.0, F2=1.0, F3=1.0, bias_filter=False,
                             Z=1.0, E=1000.0):
        if index not in best or hit.score > best[index].score:
            best[index] = hit
    result = None
    for index in sorted(best):
        hit = best[index]
        ali = hit.best_domain.alignment
        pairs = [(p, ali.target_from - 1 + i) for p, i in aligned_pairs(ali)]
        rotation = tried[index]
        brk = support(rotation, pairs, hit.score, anchor["bits"])
        if brk is None:
            continue
        if result is None or hit.score > result["bits"]:
            result = {
                "contig": anchor["contig"], "strand": anchor["strand"],
                "start": rotation["start"], "end": rotation["end"],
                "kind": "permuted", "bits": hit.score,
                "first": ali.hmm_from, "last": ali.hmm_to,
                "moved": rotation["n"], "break": brk,
            }
    return result


def overlaps_locus(item, locus):
    return (item["contig"] == locus["contig"]
            and item["strand"] == locus["strand"]
            and overlap(item["start"], item["end"],
                        locus["start"], locus["end"]) > 0)


def analyse(hmm, contigs):
    """Return (number of anchors, list of loci) for one genome."""
    anchors = find_anchors(hmm, contigs)
    candidates = []
    for anchor in anchors:
        found = best_rotation(hmm, contigs[anchor["contig"]][1], anchor, anchors)
        if found:
            candidates.append(found)
    loci = []
    for found in sorted(candidates, key=lambda x: -x["bits"]):
        # two anchors may be the two parts of one gene: keep the best
        if not any(overlaps_locus(found, locus) for locus in loci):
            loci.append(found)
    permuted = list(loci)
    for anchor in anchors:
        if any(overlaps_locus(anchor, locus) for locus in permuted):
            continue
        loci.append({
            "contig": anchor["contig"], "strand": anchor["strand"],
            "start": anchor["start"], "end": anchor["end"],
            "kind": "ordinary", "bits": anchor["bits"],
            "first": anchor["first"], "last": anchor["last"],
            "moved": "", "break": "",
        })
    loci.sort(key=lambda x: (x["contig"], x["start"], x["strand"]))
    for locus in loci:
        locus["contig_name"] = contigs[locus["contig"]][0]
    return len(anchors), loci


def genome_call(loci):
    kinds = {locus["kind"] for locus in loci}
    if not kinds:
        return "not_detected"
    if len(kinds) == 2:
        return "both"
    return kinds.pop()


# ------------------------------------------------------------------- part A

_PROFILE = None


def _init_worker(profile_path):
    global _PROFILE
    _PROFILE = load_profile(profile_path)


def _one_genome(task):
    accession, path = task
    anchors, loci = analyse(_PROFILE, read_fasta(path))
    return accession, anchors, loci


def write_tsv(path, header, rows):
    with open(path, "w", newline="\n") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(v) for v in row) + "\n")


def loci_path(out_path):
    stem = out_path[:-4] if out_path.endswith(".tsv") else out_path
    return stem + ".loci.tsv"


def run_genomes(list_path, data_dir, profile_path, out_path, workers=2):
    with open(list_path, newline="") as handle:
        accessions = [row["accession"].strip()
                      for row in csv.DictReader(handle, delimiter="\t")]
    tasks = []
    for accession in dict.fromkeys(a for a in accessions if a):
        path = genome_path(data_dir, accession)
        if path:
            tasks.append((accession, path))
        else:
            print("no genome file, skipped: " + accession, file=sys.stderr)
    workers = max(1, min(6, workers))
    if workers == 1:
        _init_worker(profile_path)
        results = [_one_genome(t) for t in tasks]
    else:
        with multiprocessing.Pool(workers, _init_worker, (profile_path,)) as pool:
            results = pool.map(_one_genome, tasks, chunksize=1)

    calls, rows = [], []
    for accession, anchors, loci in results:
        permuted = [x for x in loci if x["kind"] == "permuted"]
        best_bits = "%.1f" % max(x["bits"] for x in loci) if loci else ""
        brk = max(permuted, key=lambda x: x["bits"])["break"] if permuted else ""
        calls.append((accession, genome_call(loci), anchors, len(permuted),
                      len(loci) - len(permuted), best_bits, brk))
        for x in loci:
            rows.append((accession, x["contig_name"], x["strand"], x["start"],
                         x["end"], x["kind"], "%.1f" % x["bits"], x["first"],
                         x["last"], x["moved"]))
    write_tsv(out_path, ["accession", "call", "anchors", "permuted_loci",
                         "ordinary_loci", "best_bits", "break_position"], calls)
    write_tsv(loci_path(out_path),
              ["accession", "contig", "strand", "start", "end", "kind", "bits",
               "first", "last", "moved_letters"], rows)


# ------------------------------------------------------------------- part B

def read_targets(targets_path, data_dir):
    """Targets with coordinates turned into RNA-sense contig coordinates."""
    with open(targets_path, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    genomes = {}
    targets = []
    for row in rows:
        accession = row["accession"]
        if accession not in genomes:
            path = genome_path(data_dir, accession)
            if not path:
                raise SystemExit("no genome file for " + accession)
            genomes[accession] = dict(read_fasta(path))
        contig = genomes[accession][row["contig"]]
        rs, re_, gs, ge = (int(row[k]) for k in (
            "region_start", "region_end", "gene_start", "gene_end"))
        if row["strand"] == "-":
            size = len(contig)
            contig = revcomp(contig)
            rs, re_, gs, ge = size - re_, size - rs, size - ge, size - gs
        targets.append({
            "name": row["name"], "kind": row["kind"],
            "key": (accession, row["contig"], row["strand"]),
            "seq": contig, "rs": max(0, rs), "re": min(len(contig), re_),
            "origin": rs, "gs": gs, "ge": ge,
        })
    return targets


def junction_words(seq, gene_end, gene_start, region):
    """{word: (d, a)} in contig coordinates, smallest d first."""
    reverse = revcomp(region)
    words = {}
    for d in range(gene_end - WINDOW, gene_end + WINDOW + 1):
        if d < WORD_HALF or d > len(seq):
            continue
        for a in range(gene_start - WINDOW, gene_start + WINDOW + 1):
            if a < 0 or a + WORD_HALF > len(seq):
                continue
            word = seq[d - WORD_HALF:d] + seq[a:a + WORD_HALF]
            if "N" in word or word in words:
                continue
            if word in region or word in reverse:
                continue
            words[word] = (d, a)
    return words


def build_entries(targets):
    entries = []

    def add(target, kind, gene_end, gene_start):
        region = target["seq"][target["rs"]:target["re"]]
        for word, (d, a) in junction_words(target["seq"], gene_end,
                                           gene_start, region).items():
            entries.append({
                "target": target["name"], "kind": kind,
                "d": d - target["origin"], "a": a - target["origin"],
                "length": d - a if kind == "own_start" else "",
                "word": word, "sense": 0, "antisense": 0, "pairs": 0,
            })

    for target in targets:
        add(target, "own_start", target["ge"], target["gs"])
    fives = [t for t in targets if t["kind"] == "5S"]
    for i, one in enumerate(fives):
        for two in fives[i + 1:]:
            if one["key"] != two["key"]:
                continue
            first, second = sorted((one, two), key=lambda t: (t["gs"], t["ge"]))
            if second["gs"] - first["ge"] > NEIGHBOUR_GAP:
                continue
            add(first, "next_gene", first["ge"], second["gs"])
            add(second, "previous_gene", second["ge"], first["gs"])
    return entries


def count_words(fastq_path, entries):
    lookup = {}  # 30-mer -> list of (entry index, is reverse complement)
    for index, entry in enumerate(entries):
        lookup.setdefault(entry["word"], []).append((index, False))
        lookup.setdefault(revcomp(entry["word"]), []).append((index, True))
    size = 2 * WORD_HALF
    last_pair = [None] * len(entries)
    with gzip.open(fastq_path, "rt") as handle:
        number = 0
        while True:
            if not handle.readline():
                break
            seq = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            pair, mate = number // 2, number % 2  # mate 0 is read 1
            number += 1
            found = {}  # entry index -> seen in the sense orientation
            for i in range(len(seq) - size + 1):
                hits = lookup.get(seq[i:i + size])
                if hits:
                    for index, reverse in hits:
                        sense = reverse == (mate == 0)
                        found[index] = found.get(index, False) or sense
            for index, sense in found.items():
                entry = entries[index]
                entry["sense" if sense else "antisense"] += 1
                if last_pair[index] != pair:
                    last_pair[index] = pair
                    entry["pairs"] += 1


def run_junctions(fastq_path, targets_path, data_dir, out_path):
    entries = build_entries(read_targets(targets_path, data_dir))
    count_words(fastq_path, entries)
    seen = [e for e in entries if e["sense"] + e["antisense"]]
    seen.sort(key=lambda e: (e["target"], -(e["sense"] + e["antisense"]),
                             e["kind"], e["d"], e["a"]))
    write_tsv(out_path,
              ["target", "kind", "d", "a", "length", "word", "reads", "pairs",
               "sense_reads", "antisense_reads"],
              [(e["target"], e["kind"], e["d"], e["a"], e["length"], e["word"],
                e["sense"] + e["antisense"], e["pairs"], e["sense"],
                e["antisense"]) for e in seen])


def main(argv):
    if len(argv) in (5, 6) and argv[0] == "genomes":
        run_genomes(argv[1], argv[2], argv[3], argv[4],
                    int(argv[5]) if len(argv) == 6 else 2)
    elif len(argv) == 5 and argv[0] == "junctions":
        run_junctions(*argv[1:])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
