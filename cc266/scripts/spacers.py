"""Match intergenic spacers between two genomes and record their lengths.

Core library for the re-run of Claude Conjecture #266. Everything the page
leaves open is a named constant or a column in the output, so each reading can
be reported separately (see README, "Method notes").

Definitions used here
---------------------
gene        a GFF row of type `gene` or `pseudogene`.
intact gene a protein-coding gene that is not pseudo or partial and has exactly
            one CDS row with a protein_id present in the protein FASTA.
neighbours  two genes that are consecutive on a contig when sorted by start,
            where the left one reaches further right than every earlier gene
            and the right one is not nested inside it.
spacer      the DNA between two neighbours: right.start - left.end - 1 bases.
type        from the strands (left, right): (-,+) divergent, (+,-) convergent,
            same strand tandem.
ortholog    reciprocal best match between the intact genes of the two genomes,
            scored by the number of shared amino-acid 5-mers (see `orthologs`).
same spacer neighbours L,R in genome A whose orthologs are neighbours in genome
            B in the same arrangement (as-is, or mirrored when the region is
            reverse-complemented). The type is then the same in both genomes.
"""
import gzip
from collections import defaultdict

K = 5            # amino-acid k-mer length for protein matching
MAX_OCC = 20     # ignore k-mers found in more than this many genes of a genome
WINDOW = 30      # residues at a protein end checked for boundary agreement
CONTEXT = 2      # outer genes checked on each side of a matched spacer


# ----------------------------------------------------------------- parsing

def _attrs(field):
    out = {}
    for part in field.split(";"):
        if "=" in part:
            key, val = part.split("=", 1)
            out[key] = val
    return out


def parse_gff(lines):
    """Parse NCBI GFF3 text lines.

    Returns (contig_len, genes, repeats):
      contig_len  {seqid: length} from ##sequence-region lines
      genes       {seqid: [gene dict, ...]} sorted by (start, end, id); each has
                  id, start, end, strand, intact (bool), protein (id or None)
      repeats     {seqid: [(start, end), ...]} for direct_repeat / repeat_region
                  rows (CRISPR arrays and similar "array-like" loci)
    """
    contig_len, genes, repeats = {}, defaultdict(list), defaultdict(list)
    by_id, cds_rows = {}, defaultdict(list)
    for line in lines:
        if line.startswith("##sequence-region"):
            _, seqid, _start, end = line.split()[:4]
            contig_len[seqid] = int(end)
            continue
        if line.startswith("#") or not line.strip():
            continue
        col = line.rstrip("\n").split("\t")
        if len(col) < 9:
            continue
        seqid, ftype, start, end, strand = col[0], col[2], int(col[3]), int(col[4]), col[6]
        if ftype in ("gene", "pseudogene"):
            a = _attrs(col[8])
            g = {"id": a.get("ID", ""), "seqid": seqid, "start": start, "end": end,
                 "strand": strand, "protein": None,
                 "_coding": (ftype == "gene" and a.get("gene_biotype") == "protein_coding"
                             and a.get("pseudo") != "true" and a.get("partial") != "true"),
                 "tag": a.get("locus_tag", a.get("ID", ""))}
            genes[seqid].append(g)
            by_id[g["id"]] = g
        elif ftype == "CDS":
            a = _attrs(col[8])
            cds_rows[a.get("Parent", "")].append(a)
        elif ftype in ("direct_repeat", "repeat_region"):
            repeats[seqid].append((start, end))
    for gid, g in by_id.items():
        rows = cds_rows.get(gid, [])
        ok = (g.pop("_coding") and len(rows) == 1 and rows[0].get("pseudo") != "true"
              and rows[0].get("partial") != "true" and "protein_id" in rows[0])
        g["intact"] = ok
        if ok:
            g["protein"] = rows[0]["protein_id"]
    for seqid in genes:
        genes[seqid].sort(key=lambda g: (g["start"], g["end"], g["id"]))
        for pos, g in enumerate(genes[seqid]):
            g["pos"] = pos
    return contig_len, dict(genes), dict(repeats)


def parse_fasta(lines):
    """{protein id: sequence} from FASTA text lines (id = first word of header)."""
    seqs, name, parts = {}, None, []
    for line in lines:
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(parts)
            name, parts = line[1:].split()[0], []
        else:
            parts.append(line.strip())
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def load_genome(gff_path, faa_path):
    with gzip.open(gff_path, "rt", encoding="utf-8", errors="replace") as fh:
        contig_len, genes, repeats = parse_gff(fh)
    with gzip.open(faa_path, "rt", encoding="utf-8", errors="replace") as fh:
        proteins = parse_fasta(fh)
    for glist in genes.values():
        for g in glist:
            if g["intact"]:
                g["seq"] = proteins.get(g["protein"])
                if not g["seq"]:
                    g["intact"] = False
    return contig_len, genes, repeats


# ------------------------------------------------------------- neighbours

def spacer_type(left_strand, right_strand):
    if left_strand == "-" and right_strand == "+":
        return "divergent"
    if left_strand == "+" and right_strand == "-":
        return "convergent"
    if left_strand == right_strand and left_strand in "+-":
        return "tandem"
    return None


def neighbours(glist):
    """Yield (left, right, gap) for the neighbour pairs of one contig.

    gap = right.start - left.end - 1 and is negative when the two overlap.
    """
    max_end, holder = -1, None
    for g in glist:
        if holder is not None and holder is prev and g["end"] > prev["end"]:
            yield prev, g, g["start"] - prev["end"] - 1
        if g["end"] > max_end:
            max_end, holder = g["end"], g
        prev = g


# -------------------------------------------------------------- orthologs

def kmers(seq):
    return {seq[i:i + K] for i in range(len(seq) - K + 1)}


def orthologs(seqs_a, seqs_b):
    """Reciprocal best matches between two lists of protein sequences.

    score(a, b) = number of distinct K-mers present in both a and b, ignoring
    K-mers that occur in more than MAX_OCC proteins of either list.
    b is a's best match if its score is strictly higher than a's score with any
    other b (a tie means no best match). a and b are orthologs when each is
    the other's best match. Returns {index_a: (index_b, containment)} with
    containment = score / min(distinct K-mers in a, distinct K-mers in b).
    """
    sets_a = [kmers(s) for s in seqs_a]
    sets_b = [kmers(s) for s in seqs_b]
    index_a = defaultdict(list)
    for ia, ks in enumerate(sets_a):
        for km in ks:
            index_a[km].append(ia)
    occ_b = defaultdict(int)
    for ks in sets_b:
        for km in ks:
            occ_b[km] += 1
    best_a = {}   # ia -> [score, ib, tied]
    best_b = {}   # ib -> (score, ia, tied)
    for ib, ks in enumerate(sets_b):
        cnt = {}
        for km in ks:
            hits = index_a.get(km)
            if hits is None or len(hits) > MAX_OCC or occ_b[km] > MAX_OCC:
                continue
            for ia in hits:
                cnt[ia] = cnt.get(ia, 0) + 1
        top, top_ia, tied = 0, None, False
        for ia, s in cnt.items():
            if s > top:
                top, top_ia, tied = s, ia, False
            elif s == top:
                tied = True
            cur = best_a.get(ia)
            if cur is None or s > cur[0]:
                best_a[ia] = [s, ib, False]
            elif s == cur[0]:
                cur[2] = True
        if top_ia is not None:
            best_b[ib] = (top, top_ia, tied)
    out = {}
    for ib, (s, ia, tied) in best_b.items():
        if tied:
            continue
        sa, ib2, tied_a = best_a[ia]
        if ib2 == ib and not tied_a:
            denom = min(len(sets_a[ia]), len(sets_b[ib]))
            out[ia] = (ib, s / denom)
    return out


def ends_agree(p, q, from_start):
    """True if p and q share a K-mer at the same offset within WINDOW residues
    of the chosen end (the N-terminus when from_start, else the C-terminus).

    When this holds, the annotated gene boundary sits at the same place
    relative to conserved protein sequence in both genomes.
    """
    if not from_start:
        p, q = p[::-1], q[::-1]
    n = min(len(p), len(q), WINDOW)
    return any(p[i:i + K] == q[i:i + K] for i in range(n - K + 1))


# --------------------------------------------------------------- matching

def match_spacers(genome_a, genome_b):
    """Find the spacers present in both genomes.

    genome_x = (contig_len, genes, repeats) from load_genome. Returns
    (rows, n_orthologs). Each row is a dict describing one matched spacer:
      type, len_a, len_b (may be <= 0 when the genes overlap), contig_min
      (shorter of the two contigs), cont (lower containment of the two flanking
      ortholog pairs), bound_ok (1 if both spacer boundaries agree, see
      ends_agree), ctx (0..CONTEXT: how many further genes on BOTH sides are
      also orthologs in the same order; a tRNA gene, pseudogene or other
      non-intact gene ends the count), rep (1 if either copy overlaps a
      direct_repeat / repeat_region row, in practice CRISPR arrays), ident
      (how many of the two flanking proteins are identical in both genomes),
      and the four locus tags.
    """
    len_a, genes_a, rep_a = genome_a
    len_b, genes_b, rep_b = genome_b
    flat_a = [g for gl in genes_a.values() for g in gl if g["intact"]]
    flat_b = [g for gl in genes_b.values() for g in gl if g["intact"]]
    orth = orthologs([g["seq"] for g in flat_a], [g["seq"] for g in flat_b])
    partner = {id(flat_a[ia]): (flat_b[ib], c) for ia, (ib, c) in orth.items()}
    nb_b = {}
    for gl in genes_b.values():
        for left, right, gap in neighbours(gl):
            nb_b[(id(left), id(right))] = gap

    def flip(strand):
        return "-" if strand == "+" else "+"

    def context(ga, gb, step_a, step_b, same):
        """Count consecutive conserved genes going outward from ga / gb."""
        la, lb = genes_a[ga["seqid"]], genes_b[gb["seqid"]]
        n = 0
        for k in range(1, CONTEXT + 1):
            ia, ib = ga["pos"] + step_a * k, gb["pos"] + step_b * k
            if not (0 <= ia < len(la) and 0 <= ib < len(lb)):
                break
            hit = partner.get(id(la[ia]))
            if hit is None or hit[0] is not lb[ib]:
                break
            if (la[ia]["strand"] == lb[ib]["strand"]) != same:
                break
            n += 1
        return n

    def overlaps(reps, lo, hi):
        return any(s <= hi and e >= lo for s, e in reps)

    rows = []
    for seqid, gl in genes_a.items():
        for left, right, gap_a in neighbours(gl):
            kind = spacer_type(left["strand"], right["strand"])
            if kind is None or id(left) not in partner or id(right) not in partner:
                continue
            (ol, cl), (orr, cr) = partner[id(left)], partner[id(right)]
            if (id(ol), id(orr)) in nb_b and ol["strand"] == left["strand"] \
                    and orr["strand"] == right["strand"]:
                gap_b, same = nb_b[(id(ol), id(orr))], True
                b_lo, b_hi = ol["end"] + 1, orr["start"] - 1
            elif (id(orr), id(ol)) in nb_b and ol["strand"] == flip(left["strand"]) \
                    and orr["strand"] == flip(right["strand"]):
                gap_b, same = nb_b[(id(orr), id(ol))], False
                b_lo, b_hi = orr["end"] + 1, ol["start"] - 1
            else:
                continue
            # boundary of the left gene is its 3' end on '+', its 5' end on '-'
            ok_left = ends_agree(left["seq"], ol["seq"], from_start=(left["strand"] == "-"))
            ok_right = ends_agree(right["seq"], orr["seq"], from_start=(right["strand"] == "+"))
            if same:
                ctx = min(context(left, ol, -1, -1, True), context(right, orr, 1, 1, True))
            else:
                ctx = min(context(left, ol, -1, 1, False), context(right, orr, 1, -1, False))
            rep = (overlaps(rep_a.get(seqid, ()), left["end"] + 1, right["start"] - 1)
                   or overlaps(rep_b.get(ol["seqid"], ()), b_lo, b_hi))
            rows.append({
                "type": kind, "len_a": gap_a, "len_b": gap_b,
                "contig_min": min(len_a.get(seqid, 0), len_b.get(ol["seqid"], 0)),
                "cont": min(cl, cr), "bound_ok": int(ok_left and ok_right),
                "ctx": ctx, "rep": int(rep),
                "ident": int(left["seq"] == ol["seq"]) + int(right["seq"] == orr["seq"]),
                "a_left": left["tag"], "a_right": right["tag"],
                "b_left": ol["tag"], "b_right": orr["tag"],
            })
    return rows, len(orth)
