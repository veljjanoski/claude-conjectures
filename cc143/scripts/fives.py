"""5S rRNA genes: profile building, genome search and the permuted/ordinary call.

A 5S profile of L positions is written out twice in a row ("tandemly
duplicated", 2L positions). An ordinary gene lines up with one copy. A
permuted gene (second half first) lines up across the middle: its first part
with the end of copy 1, its second part with the start of copy 2.

Profile positions are numbered 1..L along an ordinary 5S RNA, and L+1..2L for
the second copy.
"""
import gzip
import io

import pyhmmer
from pyhmmer import easel, plan7

DNA = easel.Alphabet.dna()
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# The page's rule: "Hits scoring at least 25 bits were counted as permuted when
# 40 profile positions from the 3' part came before 8 of the first 19".
MIN_BITS = 25.0
MAX_E = 0.05
A_MIN = 40      # lined-up positions in copy 1 (the 3' part of the RNA)
B_MIN = 8       # lined-up positions among the first B_WINDOW of copy 2
B_WINDOW = 19
EDGE = 10       # a hit this close to a contig end may be cut off by it
# Joining pieces of one gene (this re-run's addition; the page does not say).
GAP_MAX = 60        # letters allowed between two pieces
OVERLAP_MAX = 20    # letters two pieces may share
REPEAT_MAX = 25     # 5S positions that two joined pieces may both cover
WHOLE = 0.8         # share of the copy-1 part that copy 2 must repeat for "tandem"


def revcomp(s):
    return s.translate(COMP)[::-1]


# ---------------------------------------------------------------- alignments

def read_stockholm(path):
    """Return (rows, gc): rows is {name: aligned text}, gc is {tag: text}."""
    rows, gc = {}, {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line == "//" or line.startswith("# "):
                continue
            if line.startswith("#=GC"):
                _, tag, text = line.split(None, 2)
                gc[tag] = gc.get(tag, "") + text
            elif line.startswith("#"):
                continue
            else:
                name, text = line.split(None, 1)
                rows[name] = rows.get(name, "") + text.strip()
    return rows, gc


def consensus_rows(rows, gc):
    """Keep the alignment columns that Rfam marks as consensus (RF line).
    Returns (list of rows as DNA text with '-' gaps, structure text)."""
    rf = gc["RF"]
    keep = [i for i, ch in enumerate(rf) if ch not in ".-_~"]
    out = []
    for text in rows.values():
        s = "".join(text[i] for i in keep).upper().replace("U", "T")
        out.append("".join(ch if ch in "ACGT" else "-" for ch in s))
    ss = "".join(gc["SS_cons"][i] for i in keep)
    return out, ss


def build_hmm(name, aligned, copies=1):
    """Profile from gapped rows of equal length; every column is a position.
    With copies=2 every row is written twice, giving the duplicated profile."""
    width = len(aligned[0])
    if any(len(r) != width for r in aligned):
        raise ValueError("rows differ in length")
    seqs = [easel.TextSequence(name=f"s{i}".encode(), sequence=row * copies)
            for i, row in enumerate(aligned)]
    msa = easel.TextMSA(name=name.encode(), sequences=seqs)
    msa.reference = "x" * (width * copies)
    builder = plan7.Builder(DNA, architecture="hand")
    hmm, _, _ = builder.build_msa(msa.digitize(DNA), plan7.Background(DNA))
    if hmm.M != width * copies:
        raise ValueError(f"profile has {hmm.M} positions, expected {width * copies}")
    return hmm


def save_hmm(hmm, path):
    # Written to memory first: on Windows pyhmmer 0.12.3 now and then hangs
    # when it writes a profile straight to a file on disk.
    buf = io.BytesIO()
    hmm.write(buf)
    with open(path, "wb") as fh:
        fh.write(buf.getvalue())


def load_hmm(path):
    with plan7.HMMFile(path) as fh:
        return fh.read()


# ------------------------------------------------------------------- genomes

def read_fasta(path):
    """List of (name, sequence in upper case) from a FASTA file (.gz or not)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    out, name, parts = [], None, []
    with opener(path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(parts).upper()))
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        out.append((name, "".join(parts).upper()))
    return out


def clean(seq):
    return "".join(ch if ch in "ACGT" else "N" for ch in seq)


# -------------------------------------------------------------------- search

def lined_up(hmm_from, hmm_text, target_text):
    """Profile positions that have a target letter lined up with them."""
    out, pos = [], hmm_from
    for h, t in zip(hmm_text, target_text):
        if h == ".":          # extra target letter between two positions
            continue
        if t != "-":
            out.append(pos)
        pos += 1
    return out


def search(hmm, contigs, report_e=1.0, cpus=1):
    """Search every contig (both strands) with nhmmer. E-values are relative
    to the contigs given, so one genome at a time gives per-genome E-values.

    Returns hit records with 0-based [start, end) on the forward strand."""
    lengths = {name: len(seq) for name, seq in contigs}
    by_name = dict(contigs)
    block = easel.DigitalSequenceBlock(DNA, [
        easel.TextSequence(name=name.encode(), sequence=clean(seq)).digitize(DNA)
        for name, seq in contigs if seq])
    hits = []
    for top in pyhmmer.hmmer.nhmmer(hmm, block, cpus=cpus, E=report_e):
        for hit in top:
            if not hit.reported:
                continue
            dom = hit.best_domain
            ali = dom.alignment
            name = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
            if ali.target_from <= ali.target_to:
                strand, start, end = "+", ali.target_from - 1, ali.target_to
            else:
                strand, start, end = "-", ali.target_to - 1, ali.target_from
            sub = by_name[name][start:end]
            hits.append({
                "contig": name, "contig_len": lengths[name], "strand": strand,
                "start": start, "end": end,
                "bits": round(hit.score, 2), "evalue": hit.evalue,
                "hmm_from": ali.hmm_from, "hmm_to": ali.hmm_to,
                "positions": lined_up(ali.hmm_from, ali.hmm_sequence, ali.target_sequence),
                "hmm_text": ali.hmm_sequence, "target_text": ali.target_sequence.upper(),
                "seq": sub if strand == "+" else revcomp(sub),
                # room between the hit and the contig ends, in gene direction
                "room_before": start if strand == "+" else lengths[name] - end,
                "room_after": lengths[name] - end if strand == "+" else start,
                # the letters that follow the hit, in gene direction (needed
                # to write out a gene that is reported in two pieces)
                "flank_after": (by_name[name][end:end + GAP_MAX] if strand == "+"
                                else revcomp(by_name[name][max(0, start - GAP_MAX):start])),
            })
    hits.sort(key=lambda h: (h["contig"], h["start"], h["strand"]))
    return hits


# ---------------------------------------------------------------------- call

def measures(positions, L):
    """Counts of lined-up profile positions, for a duplicated profile of 2L."""
    pos = set(positions)
    first = min(pos)
    return {
        "a": sum(1 for p in pos if p <= L),                      # copy 1
        "b": sum(1 for p in pos if L < p <= L + B_WINDOW),       # start of copy 2
        "c5": sum(1 for p in pos if p <= B_WINDOW),              # start of copy 1
        "d": sum(1 for p in pos if p > L),                       # copy 2
        "first": first, "last": max(pos),
        "covered": len({(p - 1) % L + 1 for p in pos}),          # distinct 5S positions
        # copy-2 positions that repeat what copy 1 already covered
        "repeat": sum(1 for p in pos if p > L and p - L >= first),
    }


def fold(positions, L):
    return {(p - 1) % L + 1 for p in positions}


def gap_between(prev, nxt):
    """Letters between two hits on one strand, in the gene's direction
    (negative if they overlap)."""
    if prev["strand"] == "+":
        return nxt["start"] - prev["end"]
    return prev["start"] - nxt["end"]


def chain(hits, L, join=True):
    """Group hits into loci. With join=True, neighbouring pieces of one gene
    (the search reports a gene with a long insertion as two hits) are joined:
    same contig and strand, at most GAP_MAX letters apart, the second piece
    further along the profile, and together not more than one gene.

    Every piece is first moved to the lowest copy of the profile it fits in,
    because an ordinary gene matches copy 1 and copy 2 equally well.
    Returns loci: dicts with the joined positions, the best piece's score and
    the summed score, in the gene's direction.
    """
    pieces = []
    for h in hits:
        pos = sorted(set(h["positions"]))
        if pos[0] > L:
            pos = [p - L for p in pos]
        pieces.append(dict(h, positions=pos))
    pieces.sort(key=lambda h: (h["contig"], h["strand"],
                               h["start"] if h["strand"] == "+" else -h["end"]))
    loci = []
    for h in pieces:
        cur = loci[-1] if loci else None
        if join and cur and cur["contig"] == h["contig"] and cur["strand"] == h["strand"]:
            prev = cur["pieces"][-1]
            gap = gap_between(prev, h)
            pos = h["positions"]
            if pos[0] <= prev["positions"][0] and pos[-1] <= L:
                pos = [p + L for p in pos]      # the start of the gene, after its end
            ok = (-OVERLAP_MAX <= gap <= GAP_MAX
                  and pos[0] > prev["positions"][0] and pos[-1] > prev["positions"][-1]
                  and len(fold(cur["positions"], L) & fold(pos, L)) <= REPEAT_MAX)
            if ok:
                cur["pieces"].append(dict(h, positions=pos))
                cur["positions"] = sorted(set(cur["positions"]) | set(pos))
                cur["seq"] += (prev.get("flank_after", "")[:gap] + h["seq"]) if gap >= 0 \
                    else h["seq"][-gap:]
                cur["bits"] = max(cur["bits"], h["bits"])
                cur["bits_sum"] = round(cur["bits_sum"] + h["bits"], 2)
                cur["evalue"] = min(cur["evalue"], h["evalue"])
                cur["start"], cur["end"] = min(cur["start"], h["start"]), max(cur["end"], h["end"])
                cur["room_after"] = h["room_after"]
                if "flank_after" in h:
                    cur["flank_after"] = h["flank_after"]
                continue
        loci.append(dict(h, pieces=[h], bits_sum=h["bits"]))
    for loc in loci:
        loc["n_pieces"] = len(loc["pieces"])
        loc.update(measures(loc["positions"], L))
    return loci


def call_locus(loc, L, a_min=A_MIN, b_min=B_MIN, min_bits=MIN_BITS, max_e=MAX_E,
               guards=True, any_position=False):
    """Class of one locus.

    'weak'      E-value above the cutoff: not counted as a detected gene.
    'ordinary'  does not cross the middle of the duplicated profile.
    'permuted'  the page's rule: at least `a_min` positions of copy 1 followed
                by at least `b_min` of the first 19 positions of copy 2, at
                `min_bits` or more.
    'low'       crosses the middle as a permuted gene would, under `min_bits`.
    'tandem'    crosses the middle, but is an ordinary gene next to (part of)
                a second one: either the copy-1 part already contains the
                start of a gene, or the copy-2 part repeats at least WHOLE of
                the copy-1 part (a contig that begins inside the first gene
                of a pair looks like that).
    'tandem' is this re-run's guard (guards=False gives the page's sentence
    as written). `any_position` replaces the 40-and-8 rule by "at
    least 8 positions on each side of the middle", to find breaks anywhere.
    """
    if loc["evalue"] > max_e:
        return "weak"
    if any_position:
        crossing = loc["a"] >= B_MIN and loc["d"] >= B_MIN
    else:
        crossing = loc["a"] >= a_min and loc["b"] >= b_min
    if not crossing:
        return "ordinary"
    if guards and (loc["c5"] >= B_MIN or loc["repeat"] >= WHOLE * loc["a"]):
        return "tandem"
    if loc["bits"] < min_bits:
        return "low"
    return "permuted"


def flags(loc, loci):
    """Warning signs for a locus, used to check permuted calls:
    'edge'      it starts or ends within EDGE letters of a contig end or of
                a stretch of unknown letters (N, a gap inside a scaffold), so
                the gene may be cut (a contig that begins inside the first
                gene of a tandem pair can look like a permuted gene);
    'neighbour' another 5S-like hit (of any strength the search reports)
                lies within GAP_MAX letters on the same strand."""
    out = []
    gap_near = ("N" in loc.get("flank_before", "")[-EDGE:].upper()
                or "N" in loc.get("flank_after", "")[:EDGE].upper())
    if loc["room_before"] <= EDGE or loc["room_after"] <= EDGE or gap_near:
        out.append("edge")
    for other in loci:
        if other is loc or other["contig"] != loc["contig"] or other["strand"] != loc["strand"]:
            continue
        if other["start"] - loc["end"] <= GAP_MAX and loc["start"] - other["end"] <= GAP_MAX:
            out.append("neighbour")
            break
    return out


def call_genome(loci, L, **rule):
    """'permuted', 'ordinary', 'both' or 'not_detected' for one genome, as on
    the page. A genome whose only 5S-like loci are 'low' or 'tandem' counts
    as detected and not permuted ('ordinary')."""
    classes = {call_locus(loc, L, **rule) for loc in loci}
    has_perm = "permuted" in classes
    has_ord = bool(classes & {"ordinary", "tandem", "low"})
    if has_perm and has_ord:
        return "both"
    if has_perm:
        return "permuted"
    if has_ord:
        return "ordinary"
    return "not_detected"
