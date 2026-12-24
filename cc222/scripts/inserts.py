"""Hairpin inserts in conserved genes: candidates, flank search, locus rule.

The page's rule, in its own words: "A custom program located GC-rich hairpins
in the GTDB genomes, and the 600 nucleotides on each side were searched with
tblastn. An insert locus required a stem of at least 9 Watson-Crick pairs, a
hit of at least 20 bits on each flank, and an insert of 38-60 nucleotides."

This module's reading of it:

1. Candidates. Every hairpin (hairpin.py) is a candidate. "GC-rich" is not
   defined on the page; here a candidate carries its number of G-C pairs and
   the cut is applied later (call_loci.py).
2. Flanks. The up to 600 letters left of the hairpin's first letter and the
   up to 600 letters right of its last letter, cut short at a contig end.
3. Search. The reference proteins are compared with each flank translated
   in all six reading frames (tblastn, or pyhmmer's phmmer as a second tool).
4. Pairs. A left-flank hit and a right-flank hit are paired when they are to
   the same protein on the same strand and in the protein's own order. For
   such a pair,

       insert = (DNA letters between the two hits)
                - 3 * (protein letters between the two hits)

   i.e. the DNA that is extra relative to the reference protein. Hits that
   overlap in the protein give a negative second term, so the formula still
   holds.

Coordinates: 0-based, inclusive, on the contig's forward strand, unless said
otherwise. Protein coordinates are 1-based inclusive.
"""
import subprocess
import sys
from collections import namedtuple
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
from hairpin import revcomp  # noqa: E402

FLANK = 600

Hit = namedtuple("Hit", "flank prot bits strand q_from q_to s_from s_to")
# flank: index into the list of flanks searched
# strand: +1 when the protein reads left to right on the flank, -1 otherwise
# s_from, s_to: first and last letter of the hit on the flank, forward strand

Pair = namedtuple("Pair", "prot strand bits_l bits_r q_l_from q_l_to q_r_from q_r_to "
                          "g_l_end g_r_start gap_dna gap_aa insert")

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AAS[16 * i + 4 * j + k]
         for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)}


def translate(dna):
    """Bacterial code (table 11); '*' for stop, 'X' for a codon with a letter
    other than ACGT. Trailing letters that do not fill a codon are dropped."""
    return "".join(CODON.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def flanks_of(seq, a, b, flank=FLANK):
    """(left sequence, its contig offset, right sequence, its contig offset)
    for a hairpin occupying seq[a..b]."""
    lo = max(0, a - flank)
    return seq[lo:a], lo, seq[b + 1:b + 1 + flank], b + 1


# ---------------------------------------------------------------- search tools

def frame_segments(dna, min_len=6):
    """Stop-free stretches of the six-frame translation of dna.

    Yields (strand, s_from, protein) where s_from is, for strand +1, the
    forward-strand position of the first letter of the first codon and, for
    strand -1, the forward-strand position of the LAST letter of the stretch
    (the first letter of its first codon on the reverse strand)."""
    n = len(dna)
    for strand, text in ((1, dna), (-1, revcomp(dna))):
        for frame in range(3):
            prot = translate(text[frame:])
            start = 0
            for piece in prot.split("*"):
                if len(piece) >= min_len:
                    first = frame + 3 * start          # on `text`
                    yield strand, (first if strand == 1 else n - 1 - first), piece
                start += len(piece) + 1


_HMMS = {}


def _query_hmms(proteins):
    """One calibrated single-sequence profile per protein (what phmmer builds
    for each query), made once per process."""
    import pyhmmer
    key = id(proteins)
    if key not in _HMMS:
        abc = pyhmmer.easel.Alphabet.amino()
        builder = pyhmmer.plan7.Builder(abc)
        background = pyhmmer.plan7.Background(abc)
        hmms = []
        for name, seq in proteins:
            dseq = pyhmmer.easel.TextSequence(name=name.encode(), sequence=seq).digitize(abc)
            hmms.append(builder.build(dseq, background)[0])
        _HMMS[key] = (abc, hmms)
    return _HMMS[key]


def search_phmmer(proteins, flank_seqs, cpus=1, min_bits=10.0):
    """Compare every protein with every flank using pyhmmer (the phmmer
    method: one profile per protein, searched against the six-frame
    translation of each flank, cut at stop codons).

    proteins: list of (name, sequence); pass the same list object on every
    call so that the profiles are built once. Returns a list of Hit, one per
    aligned domain scoring at least min_bits."""
    import pyhmmer
    abc, hmms = _query_hmms(proteins)
    targets, meta = [], []
    for fi, dna in enumerate(flank_seqs):
        for strand, s0, piece in frame_segments(dna):
            name = str(len(meta)).encode()
            targets.append(pyhmmer.easel.TextSequence(name=name, sequence=piece).digitize(abc))
            meta.append((fi, strand, s0))
    if not targets:
        return []
    block = pyhmmer.easel.DigitalSequenceBlock(abc, targets)
    hits = []
    # Loose filters, so that short weak hits reach the scoring step; the cut
    # on bits is applied here and again by the caller.
    for top in pyhmmer.hmmer.hmmsearch(hmms, block, cpus=cpus, E=1e9, domE=1e9,
                                       F1=0.3, F2=0.1, F3=0.01, bias_filter=False):
        qname = top.query.name
        qname = qname.decode() if isinstance(qname, bytes) else qname
        for hit in top:
            tname = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
            fi, strand, s0 = meta[int(tname)]
            for dom in hit.domains:
                if dom.score < min_bits:
                    continue
                al = dom.alignment
                t1, t2 = al.target_from, al.target_to        # 1-based in the piece
                if strand == 1:
                    s_from, s_to = s0 + 3 * (t1 - 1), s0 + 3 * t2 - 1
                else:
                    s_to, s_from = s0 - 3 * (t1 - 1), s0 - 3 * t2 + 1
                hits.append(Hit(fi, qname, float(dom.score), strand,
                                al.hmm_from, al.hmm_to, s_from, s_to))
    return hits


TBLASTN_FIELDS = "qseqid sseqid bitscore qstart qend sstart send"


def parse_tblastn(lines, min_bits=10.0):
    """Hits from tblastn tabular output with the columns of TBLASTN_FIELDS.
    Subject names are the flank indexes. sstart > send marks the reverse strand."""
    hits = []
    for line in lines:
        if not line.strip():
            continue
        q, s, bits, qs, qe, ss, se = line.rstrip("\n").split("\t")[:7]
        bits, qs, qe, ss, se = float(bits), int(qs), int(qe), int(ss), int(se)
        if bits < min_bits:
            continue
        strand = 1 if ss <= se else -1
        hits.append(Hit(int(s), q, bits, strand, qs, qe, min(ss, se) - 1, max(ss, se) - 1))
    return hits


def exe_path(p):
    """A program path that also works when it is given relative to the current
    folder (Windows starts a program only from its full path)."""
    p = str(p)
    if Path(p).exists() or Path(p + ".exe").exists():
        return str(Path(p).resolve())
    return p


def search_tblastn(tblastn_exe, protein_fasta, flank_seqs, workdir, min_bits=10.0, tag="flanks",
                   evalue="10", searchsp="1000000"):
    """Run NCBI tblastn (bacterial code) of the proteins in protein_fasta
    against the flanks. Returns a list of Hit.

    The page gives no tblastn settings. Two things are set here:

    -searchsp fixes the size of the "search space" that tblastn uses to turn
    a score into an E-value. Without it that size grows with the number of
    flanks given in one run, and so does the score a hit needs to be
    reported: the same flank then gives different weak hits depending on
    which other flanks are searched with it. With it, the hits of a flank
    depend on that flank alone.

    -evalue is left at tblastn's default of 10. With a search space of
    1,000,000 this lets through hits down to about 17 bits, a little below
    the 20 bits that the rule asks for. (Which hits tblastn reports, and how
    far it extends them, depends on this limit; scan_genomes.py takes other
    values to test that.) searchsp="0" leaves the search space to tblastn."""
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    subject = workdir / f"{tag}.fna"
    n = 0
    with open(subject, "w", newline="\n") as fh:
        for fi, dna in enumerate(flank_seqs):
            if len(dna) >= 3:
                fh.write(f">{fi}\n{dna}\n")
                n += 1
    if n == 0:
        subject.unlink()
        return []
    cmd = [exe_path(tblastn_exe), "-query", str(protein_fasta), "-subject", str(subject),
           "-db_gencode", "11", "-evalue", str(evalue), "-max_target_seqs", "1000000",
           "-outfmt", "6 " + TBLASTN_FIELDS]
    if str(searchsp) != "0":
        cmd += ["-searchsp", str(searchsp)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    subject.unlink()
    return parse_tblastn(res.stdout.splitlines(), min_bits)


# ------------------------------------------------------------------ locus rule

def pair_hits(left_hits, right_hits, left_off, right_off):
    """All pairs of a left-flank hit and a right-flank hit to the same protein
    on the same strand and in the protein's order. Offsets are the contig
    positions of the first letter of each flank."""
    by = {}
    for h in right_hits:
        by.setdefault((h.prot, h.strand), []).append(h)
    pairs = []
    for L in left_hits:
        for R in by.get((L.prot, L.strand), ()):
            g_l_end = left_off + L.s_to
            g_r_start = right_off + R.s_from
            gap_dna = g_r_start - g_l_end - 1
            if L.strand == 1:           # protein start is on the left
                in_order = R.q_from > L.q_from and R.q_to > L.q_to
                gap_aa = R.q_from - L.q_to - 1
            else:                       # protein start is on the right
                in_order = L.q_from > R.q_from and L.q_to > R.q_to
                gap_aa = L.q_from - R.q_to - 1
            if not in_order:
                continue
            pairs.append(Pair(L.prot, L.strand, L.bits, R.bits, L.q_from, L.q_to,
                              R.q_from, R.q_to, g_l_end, g_r_start, gap_dna, gap_aa,
                              gap_dna - 3 * gap_aa))
    return pairs


def qualifies(pair, min_bits=20.0, min_insert=38, max_insert=60):
    return (pair.bits_l >= min_bits and pair.bits_r >= min_bits
            and min_insert <= pair.insert <= max_insert)
