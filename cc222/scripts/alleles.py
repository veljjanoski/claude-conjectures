"""Compare alleles of one gene: with an insert (after cutting the insert out)
and without.

    extract   Collect coding sequences of one reference protein.
              "intact": every place in the listed genomes where tblastn aligns
              the whole protein, end to end and without gaps.
              "interrupted": for every insert locus of that gene whose DNA
              edges are known (boundaries.py), the DNA on each side of the
              insert (the gene's length plus 100 letters) is joined with the
              insert cut out, and the same
              whole-protein alignment is asked of the joined sequence.
              A stop codon inside an alignment is kept and reported.

    compare   Within each class, join the distinct sequences into a tree by
              always adding the sequence closest to one already in the tree
              (fewest differing letters; a minimum spanning tree). Along each
              link of at most MAX_DIFF differing letters, every codon that
              differs is counted as synonymous (same amino acid),
              nonsynonymous, or stop (one of the two codons is a stop codon;
              sequences with a stop codon are kept in the tree). With N
              changed codons in total, the number of stops expected if
              changes fell at random is N times the share of all possible
              one-letter changes of the sequences that make a stop codon.

Usage:
    python -I alleles.py extract GENE TBLASTN QUERIES.faa DATA_DIR OUT_PREFIX
                         lists=LIST.tsv[,LIST.tsv...] loci=WINDOWS.tsv:BOUNDS.inserts.tsv[,...]
                         [trim=N]

trim=N compares the gene without its first and last N amino acids: the
alignment must then cover the amino acids in between, without gaps, and only
their codons are kept. (tblastn drops end letters that do not match, so with
trim=0 an allele that differs from the reference in its first or last amino
acid is lost.)
    python -I alleles.py compare OUT_PREFIX [max_diff=10]
"""
import csv
import subprocess
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import hairpin  # noqa: E402
import inserts  # noqa: E402

SIDE_EXTRA = 100          # letters kept on each side of a cut-out insert, beyond the gene's own length
BATCH = 40
FIELDS = "qseqid sseqid bitscore qstart qend sstart send length gaps"


def whole_protein_hits(tblastn, query_fa, qlen, subject_fa, trim=0):
    """(subject id, first, last, strand, bits) of gap-free alignments of the whole
    protein. With trim > 0 the first and last `trim` amino acids need not be
    aligned, and first..last is the DNA of the amino acids between them."""
    cmd = [inserts.exe_path(tblastn), "-query", str(query_fa), "-subject", str(subject_fa), "-db_gencode", "11",
           "-seg", "no", "-comp_based_stats", "0", "-max_target_seqs", "1000000",
           "-searchsp", "1000000",          # so that a genome's hits do not depend on its batch
           "-outfmt", "6 " + FIELDS]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    out = []
    for line in res.stdout.splitlines():
        q, s, bits, qs, qe, ss, se, length, gaps = line.split("\t")
        span = coding_span(int(qs), int(qe), int(ss), int(se), int(length), int(gaps), qlen, trim)
        if span:
            out.append((s,) + span + (float(bits),))
    return out


def coding_span(qs, qe, ss, se, length, gaps, qlen, trim=0):
    """(first, last, strand) on the subject, 1-based, of the DNA that encodes
    amino acids trim+1 .. qlen-trim, or None when the alignment (protein
    qs..qe on subject ss..se) does not cover them or holds a gap."""
    if gaps or qs > trim + 1 or qe < qlen - trim:
        return None
    if trim == 0 and length != qlen:
        return None
    skip, n = 3 * (trim + 1 - qs), 3 * (qlen - 2 * trim)
    if ss <= se:
        return ss + skip, ss + skip + n - 1, 1
    return ss - skip - n + 1, ss - skip, -1


def extract(argv):
    gene, tblastn, queries, data_dir, prefix = argv[:5]
    opt = dict(a.split("=", 1) for a in argv[5:])
    prot = dict(hairpin.read_fasta(queries))[gene]
    trim = int(opt.get("trim", "0"))
    work = Path(prefix + "_tmp")
    work.mkdir(parents=True, exist_ok=True)
    qfa = work / "query.faa"
    qfa.write_text(f">{gene}\n{prot}\n")
    rows = []

    def run(subjects, cls):
        """subjects: list of (id, sequence, extra dict)."""
        if not subjects:
            return
        sfa = work / "subject.fna"
        with open(sfa, "w", newline="\n") as fh:
            for i, (sid, seq, _) in enumerate(subjects):
                fh.write(f">{i}\n{seq}\n")
        for s, lo, hi, strand, bits in whole_protein_hits(tblastn, qfa, len(prot), sfa, trim):
            sid, seq, extra = subjects[int(s)]
            cds = seq[lo - 1:hi]
            if strand == -1:
                cds = hairpin.revcomp(cds)
            # the codon (counted from 1) at which the two sides of a cut-out insert meet
            joint = extra.get("joint")
            codon = ""
            if joint is not None and lo - 1 <= joint <= hi:
                codon = ((joint - (lo - 1)) if strand == 1 else (hi - joint)) // 3 + 1 + trim
            if set(cds) <= set("ACGT"):
                rows.append(dict(cls=cls, source=sid, bits=bits, cds=cds, joint_codon=codon,
                                 genome=extra["genome"], locus=extra["locus"], insert=extra["insert"]))

    # interrupted alleles: insert cut out
    carriers = set()
    for pair in opt.get("loci", "").split(","):
        if not pair:
            continue
        windows_path, bounds_path = pair.split(":")
        with open(bounds_path, newline="", encoding="utf-8") as fh:
            bounds = {r["locus"]: r for r in csv.DictReader(fh, delimiter="\t")}
        subjects = []
        with open(windows_path, newline="", encoding="utf-8") as fh:
            for w in csv.DictReader(fh, delimiter="\t"):
                if w["gene"] != gene:
                    continue
                carriers.add(w["genome"])
                b = bounds.get(w["locus"], {})
                if not b.get("dna_insert") or not b.get("edge_range"):
                    continue
                files = sorted((Path(data_dir) / "genomes" / w["genome"]).glob("*_genomic.fna.gz"))
                seq = dict(hairpin.read_fasta(files[0]))[w["contig"]]
                start = int(w["window_start"]) - 1 + int(b["edge_range"].split("-")[0])   # 0-based
                d = int(b["dna_insert"])
                side = 3 * len(prot) + SIDE_EXTRA
                left = seq[max(0, start - side):start]
                joined = left + seq[start + d:start + d + side]
                subjects.append((f"{w['genome']}|{w['locus']}", joined,
                                 dict(genome=w["genome"], locus=w["locus"], insert=d, joint=len(left))))
        run(subjects, "interrupted")
    n_int = len(rows)

    # intact alleles in whole genomes
    accs = []
    for path in opt.get("lists", "").split(","):
        if path:
            with open(path, newline="", encoding="utf-8") as fh:
                accs += [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
    accs = sorted(set(accs))
    for i in range(0, len(accs), BATCH):
        subjects = []
        for acc in accs[i:i + BATCH]:
            files = sorted((Path(data_dir) / "genomes" / acc).glob("*_genomic.fna.gz"))
            if files:
                for contig, seq in hairpin.read_fasta(files[0]):
                    subjects.append((f"{acc}|{contig}", seq, dict(genome=acc, locus="", insert="")))
        run(subjects, "intact")
        if (i // BATCH) % 10 == 0:
            print(f"  {min(i + BATCH, len(accs))} of {len(accs)} genomes", file=sys.stderr, flush=True)

    with open(prefix + ".alleles.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("class\tgenome\tlocus\tinsert\tjoint_codon\tcarrier_genome\tbits\tinternal_stops\t"
                 "protein\tcds\n")
        for r in rows:
            aa = inserts.translate(r["cds"])
            fh.write("\t".join(map(str, (r["cls"], r["genome"], r["locus"], r["insert"], r["joint_codon"],
                                         int(r["genome"] in carriers), r["bits"], aa.count("*"), aa,
                                         r["cds"]))) + "\n")
    print(f"{gene}: {n_int} interrupted alleles with the insert cut out, {len(rows) - n_int} intact alleles")


def tree_links(seqs):
    """Minimum spanning tree over sequences of equal length: list of (i, j, differences)."""
    n = len(seqs)
    if n < 2:
        return []

    def dist(i, j):
        return sum(a != b for a, b in zip(seqs[i], seqs[j]))

    best = {j: (dist(0, j), 0) for j in range(1, n)}
    links = []
    while best:
        j = min(best, key=lambda k: (best[k][0], k))
        d, i = best.pop(j)
        links.append((i, j, d))
        for k in best:
            dk = dist(j, k)
            if dk < best[k][0]:
                best[k] = (dk, j)
    return links


def stop_share(seqs):
    """Share of all one-letter changes (inside codons that are not stops) that make a stop codon."""
    total = stops = 0
    for s in seqs:
        for i in range(0, len(s) - 2, 3):
            codon = s[i:i + 3]
            if inserts.CODON.get(codon, "X") in "*X":
                continue
            for k in range(3):
                for letter in "ACGT":
                    if letter != codon[k]:
                        total += 1
                        stops += inserts.CODON[codon[:k] + letter + codon[k + 1:]] == "*"
    return stops / total if total else 0.0


def synonymous_share(seqs):
    """Share of all one-letter changes (inside codons that are not stops) that leave the amino acid as it is."""
    total = same = 0
    for s in seqs:
        for i in range(0, len(s) - 2, 3):
            codon = s[i:i + 3]
            aa = inserts.CODON.get(codon, "X")
            if aa in "*X":
                continue
            for k in range(3):
                for letter in "ACGT":
                    if letter != codon[k]:
                        total += 1
                        same += inserts.CODON[codon[:k] + letter + codon[k + 1:]] == aa
    return same / total if total else 0.0


def compare(argv):
    prefix = argv[0]
    opt = {"max_diff": "10"}
    opt.update(a.split("=", 1) for a in argv[1:])
    max_diff = int(opt["max_diff"])
    with open(prefix + ".alleles.tsv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    lines = [("class", "alleles", "distinct", "with_internal_stop", "links_used", "changed_letters",
              "synonymous", "nonsynonymous", "stop", "stop_share", "stops_expected_at_random",
              "synonymous_share", "synonymous_expected_at_random")]
    for cls, pick in (("interrupted", lambda r: r["class"] == "interrupted"),
                      ("intact", lambda r: r["class"] == "intact" and r["carrier_genome"] == "0")):
        rs = [r for r in rows if pick(r)]
        with_stop = sum(int(r["internal_stops"]) > 0 for r in rs)
        seqs = sorted({r["cds"] for r in rs})         # alleles with a stop codon stay in the tree
        tally = Counter()
        used = letters = 0
        for i, j, d in tree_links(seqs):
            if d > max_diff:
                continue
            used += 1
            letters += d
            a, b = seqs[i], seqs[j]
            for c in range(0, len(a) - 2, 3):
                ca, cb = a[c:c + 3], b[c:c + 3]
                if ca == cb:
                    continue
                aa, ab = inserts.CODON[ca], inserts.CODON[cb]
                if aa == ab:
                    tally["syn"] += 1
                elif "*" in (aa, ab):
                    tally["stop"] += 1
                else:
                    tally["non"] += 1
        share = stop_share(seqs)
        changes = sum(tally.values())
        lines.append((cls, len(rs), len(seqs), with_stop, used, letters, tally["syn"], tally["non"],
                      tally["stop"], f"{share:.4f}", f"{changes * share:.1f}",
                      f"{synonymous_share(seqs):.4f}", f"{changes * synonymous_share(seqs):.1f}"))
    with open(prefix + ".compare.tsv", "w", newline="\n", encoding="utf-8") as fh:
        for ln in lines:
            fh.write("\t".join(map(str, ln)) + "\n")
            print("\t".join(map(str, ln)))


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("extract", "compare"):
        sys.exit(__doc__)
    (extract if sys.argv[1] == "extract" else compare)(sys.argv[2:])
