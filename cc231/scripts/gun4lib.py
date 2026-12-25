"""Shared finders for the re-run of Claude Conjecture #231.

Everything here works on plain sequence strings; nothing reads NCBI gene
annotation. Coordinates are 0-based, half-open, and "oriented": a locus is
described on the strand that encodes the GUN4-type gene, so "downstream" always
means larger coordinates. `to_contig` converts back.
"""
import gzip
import re

import numpy as np

# the page's 16-letter motif, W = A or T, searched on both strands
MOTIF = "TTCCGWTACCTGGCAC"
MOTIF_MAX_MISMATCH = 2
# the page's protein signature: W-x3-[ST]-x3-[FY]-[GS]-[FYLIVW]-[STRKNG]-x-Q
# "x" is any amino acid: a stop codon or an unreadable codon does not count
SIGNATURE = "W[^*X]{3}[ST][^*X]{3}[FY][GS][FYLIVW][STRKNG][^*X]Q"
SIGNATURE_AA = 14
_SIG_RE = re.compile("(?=(" + SIGNATURE + "))")

_COMP = bytes.maketrans(b"ACGTRYKMSWBDHVNacgtrykmswbdhvn", b"TGCAYRMKSWVHDBNtgcayrmkswvhdbn")
_AA = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"  # codons in ACGT order
_AA_ARR = np.frombuffer((_AA + "X").encode(), dtype=np.uint8)
_BASE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    _BASE[ord(_b)] = _i
    _BASE[ord(_b.lower())] = _i


def read_fasta(path):
    """Yield (name, sequence in upper case) from a FASTA file, gzipped or not."""
    opener = gzip.open if str(path).endswith(".gz") else open
    name, parts = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts).upper()


def revcomp(seq):
    return seq.encode().translate(_COMP)[::-1].decode()


def translate(seq, frame=0):
    """Translate from `frame` to the last whole codon. Stop = '*', any codon with a non-ACGT letter = 'X'."""
    n = (len(seq) - frame) // 3
    if n <= 0:
        return ""
    codes = _BASE[np.frombuffer(seq.encode(), dtype=np.uint8)[frame:frame + 3 * n]].reshape(n, 3)
    idx = codes[:, 0].astype(np.int16) * 16 + codes[:, 1] * 4 + codes[:, 2]
    idx[(codes == 4).any(axis=1)] = 64
    return _AA_ARR[idx].tobytes().decode()


def to_contig(pos, strand, contig_len):
    """Oriented position -> position on the contig's forward strand (a boundary, not a base index)."""
    return pos if strand == "+" else contig_len - pos


def find_motif(seq, max_mismatch=MOTIF_MAX_MISMATCH, motif=MOTIF):
    """All copies of the motif with at most `max_mismatch` mismatches, on both strands.

    Returns a list of (start, strand, mismatches) with `start` on the forward strand of `seq`.
    A letter that is not A, C, G or T counts as a mismatch.
    """
    arr = np.frombuffer(seq.encode(), dtype=np.uint8)
    k = len(motif)
    out = []
    if len(arr) < k:
        return out
    for strand, pattern in (("+", motif), ("-", revcomp(motif))):
        mism = np.zeros(len(arr) - k + 1, dtype=np.uint8)
        for j, ch in enumerate(pattern):
            col = arr[j:len(arr) - k + 1 + j]
            if ch == "W":
                mism += (col != ord("A")) & (col != ord("T"))
            else:
                mism += col != ord(ch)
        for pos in np.flatnonzero(mism <= max_mismatch):
            out.append((int(pos), strand, int(mism[pos])))
    out.sort()
    return out


def find_signature(seq):
    """Every match of the protein signature in the six reading frames of `seq`.

    Returns dicts with, in oriented coordinates of the strand that carries the match:
      strand, sig_start, sig_end (nucleotides of the 14 codons),
      orf_start (first codon after the previous stop, or the frame's first codon),
      stop (first letter of the stop codon that ends the frame; None if the contig ends first),
      orf_aa (codons from orf_start up to the stop or contig end), sig_aa (the 14 residues).
    """
    hits = []
    n = len(seq)
    for strand in "+-":
        s = seq if strand == "+" else revcomp(seq)
        for frame in range(3):
            prot = translate(s, frame)
            for m in _SIG_RE.finditer(prot):
                i = m.start()
                prev_stop = prot.rfind("*", 0, i)
                next_stop = prot.find("*", i)
                orf_start_aa = prev_stop + 1
                end_aa = next_stop if next_stop >= 0 else len(prot)
                hits.append(dict(
                    strand=strand, sig_start=frame + 3 * i, sig_end=frame + 3 * (i + SIGNATURE_AA),
                    orf_start=frame + 3 * orf_start_aa,
                    stop=(frame + 3 * next_stop) if next_stop >= 0 else None,
                    orf_aa=end_aa - orf_start_aa, sig_aa=m.group(1),
                    orf_prot=prot[orf_start_aa:end_aa], contig_len=n))
    hits.sort(key=lambda h: (to_contig(h["sig_start"], h["strand"], n), h["strand"]))
    return hits


def gene_ends(hits):
    """One locus per gene end: of several signature matches that run to the same stop codon,
    keep the one nearest the stop. Matches whose frame leaves the contig are all kept.
    Adds `n_signatures` (matches that share the stop codon)."""
    best, count = {}, {}
    for h in hits:
        if h["stop"] is None:
            continue
        key = (h["strand"], h["stop"])
        count[key] = count.get(key, 0) + 1
        if key not in best or h["sig_start"] > best[key]["sig_start"]:
            best[key] = h
    out = []
    for h in hits:
        key = (h["strand"], h["stop"])
        if h["stop"] is None:
            out.append(dict(h, n_signatures=1))
        elif best[key] is h:
            out.append(dict(h, n_signatures=count[key]))
    return out


def orfs_six_frame(seq, min_aa=30):
    """Stop-to-stop open reading frames of at least `min_aa` codons in all six frames.

    Returns dicts: strand, start, end (oriented nucleotides, stop codon excluded), prot,
    left_open (no stop before it: the frame begins at the sequence edge),
    right_open (no stop after it).
    """
    out = []
    for strand in "+-":
        s = seq if strand == "+" else revcomp(seq)
        for frame in range(3):
            prot = translate(s, frame)
            pos = 0
            pieces = prot.split("*")
            for k, piece in enumerate(pieces):
                if len(piece) >= min_aa:
                    out.append(dict(strand=strand, start=frame + 3 * pos, end=frame + 3 * (pos + len(piece)),
                                    prot=piece, left_open=(k == 0), right_open=(k == len(pieces) - 1)))
                pos += len(piece) + 1
    return out


# My reading of "the conserved sequence that follows variable segments" (the page does not print
# it): in the trial genomes the genes beside the motif end in TCTYGC, 2 to 5 letters, AGACTTGT.
TAIL_LEFT, TAIL_RIGHT = "TCTYGC", "AGACTTGT"
TAIL_GAPS = (2, 3, 4, 5)


def find_tail(seq):
    """Best match of the conserved tail in `seq` (one strand): (start, end, mismatches) or None.

    Mismatches are counted over the 14 fixed letters (Y = C or T). Ties go to the earliest match.
    """
    best = None
    n, a, b = len(seq), len(TAIL_LEFT), len(TAIL_RIGHT)
    for i in range(n - a - b - min(TAIL_GAPS) + 1):
        left = sum(1 for c, t in zip(seq[i:i + a], TAIL_LEFT) if not (c == t or (t == "Y" and c in "CT")))
        if left > 2:
            continue
        for gap in TAIL_GAPS:
            j = i + a + gap
            if j + b > n:
                break
            mism = left + sum(1 for c, t in zip(seq[j:j + b], TAIL_RIGHT) if c != t)
            if best is None or mism < best[2]:
                best = (i, j + b, mism)
    return best
