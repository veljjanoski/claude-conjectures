"""Turn the scan output into insert loci, for the main rule and its variants.

Reads the per-genome files written by scan_genomes.py and applies the cuts:

    stem      at least MIN_STEM Watson-Crick pairs            (page: 9)
    gc        at least MIN_GC of the stem's pairs are G-C     (page: "GC-rich",
              no number; main reading here: half)
    bits      each flank hit scores at least MIN_BITS         (page: 20)
    insert    MIN_INSERT..MAX_INSERT extra letters            (page: 38-60)
    abut      the two hits leave at most MAX_GAP_AA amino acids of the
              protein unaccounted for between them, and overlap by at most
              as many (not on the page; see below)

The last cut ties the extra DNA to the hairpin. Without it, two weak hits
anywhere in the 600-letter flanks can pair up by chance, or a real length
difference elsewhere in the gene is credited to a hairpin that merely sits
nearby. It was added after the first 90 genomes showed both.

A hairpin is an insert locus when at least one pair of its flank hits (same
protein, same strand, protein order kept; see inserts.py) passes the cuts.
Hairpins of one genome whose pairs are to the same protein and whose gaps
between the two hits overlap are one insert; the one with the longest stem
(then the higher summed score) represents it.

Writes into OUT_DIR:
    loci.tsv            the inserts under the main rule
    genome_counts.tsv   one row per scanned genome
    variants.tsv        inserts and genomes under every variant of the cuts

With data=DATA_DIR each insert is also labelled by what it does to the
gene's reading frame (column `frame`):
    shift   its length is not a multiple of three
    stop    a multiple of three, with a stop codon between the two hits
    open    a multiple of three, no stop codon between the two hits

Usage:
    python -I call_loci.py SCAN_DIR LIST.tsv GENES.tsv OUT_DIR [prefix=NAME] [data=DATA_DIR]
                           [set=CUT:VALUE ...]

set=min_gc:0 (for example) changes a cut of the main rule; it only makes sense
on a scan that was run with a limit at least as loose.
"""
import csv
import sys
from collections import Counter, defaultdict, namedtuple
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import hairpin  # noqa: E402
import inserts  # noqa: E402

MAIN = dict(min_stem=9, min_gc=0.5, min_bits=20.0, min_insert=38, max_insert=60, max_gap_aa=10)

VARIANTS = [
    ("main", {}),
    ("stem >= 10", dict(min_stem=10)),
    ("stem >= 11", dict(min_stem=11)),
    ("stem >= 12", dict(min_stem=12)),
    ("G-C pairs >= 60% of stem", dict(min_gc=0.6)),
    ("G-C pairs >= 70% of stem", dict(min_gc=0.7)),
    ("every reported hit (about 17 bits and up)", dict(min_bits=0.0)),
    ("bits >= 30", dict(min_bits=30.0)),
    ("bits >= 40", dict(min_bits=40.0)),
    ("insert 42-54", dict(min_insert=42, max_insert=54)),
    ("insert 30-60", dict(min_insert=30, max_insert=60)),
    ("insert 20-60", dict(min_insert=20, max_insert=60)),
    ("hits within 5 amino acids", dict(max_gap_aa=5)),
    ("hits within 20 amino acids", dict(max_gap_aa=20)),
    ("hits anywhere in the flanks", dict(max_gap_aa=10 ** 6)),
    ("hits anywhere, bits >= 30", dict(max_gap_aa=10 ** 6, min_bits=30.0)),
    ("hits anywhere, bits >= 40", dict(max_gap_aa=10 ** 6, min_bits=40.0)),
]

Hairpin = namedtuple("Hairpin", "genome contig contig_len a b stem gc left_len right_len seq pairs "
                                "singles", defaults=(None,))
Single = namedtuple("Single", "side prot strand bits q_from q_to dist")
PairRow = namedtuple("PairRow", "prot strand bits_l bits_r q_l_from q_l_to q_r_from q_r_to "
                                "g_l_end g_r_start gap_dna gap_aa insert")


def read_scan(path):
    """(header dict, list of Hairpin) from one scan file."""
    header, hairpins = {}, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] == "#genome":
                header = {"genome": p[1]}
                header.update(kv.split("=", 1) for kv in p[2:])
            elif p[0] == "H":
                hairpins.append(Hairpin(header["genome"], p[1], int(p[2]), int(p[3]), int(p[4]),
                                        int(p[5]), int(p[6]), int(p[7]), int(p[8]), p[11], [], []))
            elif p[0] == "S":
                hairpins[-1].singles.append(Single(p[1], p[2], int(p[3]), float(p[4]), int(p[5]),
                                                   int(p[6]), int(p[7])))
            elif p[0] == "P":
                hairpins[-1].pairs.append(PairRow(p[1], int(p[2]), float(p[3]), float(p[4]),
                                                  *(int(x) for x in p[5:14])))
    return header, hairpins


def passing_pairs(h, min_stem, min_gc, min_bits, min_insert, max_insert, max_gap_aa):
    if h.stem < min_stem or h.gc < min_gc * h.stem:
        return []
    return [p for p in h.pairs if p.bits_l >= min_bits and p.bits_r >= min_bits
            and min_insert <= p.insert <= max_insert and abs(p.gap_aa) <= max_gap_aa]


def call(hairpins, **cuts):
    """Insert loci of one genome: list of (Hairpin, PairRow), one per insert."""
    cand = []
    for h in hairpins:
        ok = passing_pairs(h, **cuts)
        if ok:
            best = max(ok, key=lambda p: (p.bits_l + p.bits_r, -p.g_l_end))
            cand.append((h, best))
    cand.sort(key=lambda hp: (-hp[0].stem, -(hp[1].bits_l + hp[1].bits_r), hp[0].contig, hp[0].a))
    kept = []
    for h, p in cand:
        clash = any(h.contig == k.contig and p.prot == q.prot
                    and p.g_l_end <= q.g_r_start and q.g_l_end <= p.g_r_start
                    for k, q in kept)
        if not clash:
            kept.append((h, p))
    kept.sort(key=lambda hp: (hp[0].contig, hp[0].a))
    return kept


def frame_effect(seq, pair):
    """shift / stop / open, from the contig sequence and the pair of hits."""
    if pair.insert % 3:
        return "shift"
    between = seq[pair.g_l_end + 1:pair.g_r_start]
    if pair.strand == -1:
        between = hairpin.revcomp(between)
    return "stop" if "*" in inserts.translate(between) else "open"


def main():
    scan_dir, listing, genes_path, out_dir = (Path(x) for x in sys.argv[1:5])
    prefix, data_dir = "", None
    for arg in sys.argv[5:]:
        k, v = arg.split("=", 1)
        if k == "prefix":
            prefix = v
        elif k == "data":
            data_dir = Path(v)
        elif k == "set":                       # e.g. set=min_gc:0 changes the main rule itself
            name, value = v.split(":", 1)
            if name not in MAIN:
                sys.exit(f"unknown cut {name}")
            MAIN[name] = type(MAIN[name])(float(value))
        else:
            sys.exit(f"unknown option {k}")
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(listing, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    with open(genes_path, newline="", encoding="utf-8") as fh:
        genes = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}

    scans = {}
    for r in rows:
        f = scan_dir / f"{r['accession']}.tsv"
        if f.exists():
            scans[r["accession"]] = read_scan(f)
    meta = {r["accession"]: r for r in rows}

    counts = {name: [0, 0] for name, _ in VARIANTS}          # inserts, genomes
    frames = Counter()
    per_gene = defaultdict(lambda: [0, set()])
    with open(out_dir / f"{prefix}loci.tsv", "w", newline="\n", encoding="utf-8") as loci, \
            open(out_dir / f"{prefix}genome_counts.tsv", "w", newline="\n", encoding="utf-8") as gc:
        loci.write("genome\tpage_named\tcontig\tcontig_len\thairpin_start\thairpin_end\tstem\tgc_pairs\t"
                   "gene\trefseq_gene\tproduct\tstrand\tinsert\tbits_left\tbits_right\t"
                   "left_hit_end\tright_hit_start\tgap_aa\tto_contig_end\tframe\thairpin\n")
        gc.write("genome\trole\tpage_named\tgtdb_genus\tcontigs\tletters\thairpins_scanned\tinserts\tgenes\n")
        for acc in sorted(scans):
            header, hairpins = scans[acc]
            for name, change in VARIANTS:
                found = call(hairpins, **{**MAIN, **change})
                counts[name][0] += len(found)
                counts[name][1] += bool(found)
                if name != "main":
                    continue
                contigs = {}
                if data_dir is not None and found:
                    files = sorted((data_dir / "genomes" / acc).glob("*_genomic.fna.gz"))
                    contigs = dict(hairpin.read_fasta(files[0])) if files else {}
                for h, p in found:
                    effect = frame_effect(contigs[h.contig], p) if h.contig in contigs else ""
                    frames[effect] += 1
                    g = genes.get(p.prot, {})
                    edge = min(h.a, h.contig_len - 1 - h.b)
                    loci.write("\t".join(map(str, (
                        acc, meta[acc].get("page_named", ""), h.contig, h.contig_len, h.a + 1, h.b + 1,
                        h.stem, h.gc, p.prot, g.get("refseq_gene", ""), g.get("refseq_product", ""),
                        "+" if p.strand == 1 else "-", p.insert, p.bits_l, p.bits_r,
                        p.g_l_end + 1, p.g_r_start + 1, p.gap_aa, edge, effect, h.seq))) + "\n")
                    per_gene[p.prot][0] += 1
                    per_gene[p.prot][1].add(acc)
                gc.write("\t".join(map(str, (
                    acc, meta[acc].get("role", ""), meta[acc].get("page_named", ""),
                    meta[acc].get("gtdb_genus", ""), header.get("contigs", ""), header.get("letters", ""),
                    len(hairpins), len(found), ",".join(sorted({p.prot for _, p in found}))))) + "\n")
    with open(out_dir / f"{prefix}variants.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("variant\tgenomes_scanned\tinserts\tgenomes_with_insert\n")
        for name, _ in VARIANTS:
            fh.write(f"{name}\t{len(scans)}\t{counts[name][0]}\t{counts[name][1]}\n")
    with open(out_dir / f"{prefix}gene_counts.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("gene\trefseq_gene\tproduct\tinserts\tgenomes\n")
        for prot in sorted(per_gene, key=lambda k: -per_gene[k][0]):
            g = genes.get(prot, {})
            fh.write(f"{prot}\t{g.get('refseq_gene', '')}\t{g.get('refseq_product', '')}\t"
                     f"{per_gene[prot][0]}\t{len(per_gene[prot][1])}\n")
    if data_dir is not None:
        with open(out_dir / f"{prefix}frame_counts.tsv", "w", newline="\n", encoding="utf-8") as fh:
            fh.write("frame\tinserts\n")
            for k in ("shift", "stop", "open"):
                fh.write(f"{k}\t{frames[k]}\n")
    print(f"{len(scans)} genomes; main rule: {counts['main'][0]} inserts in {counts['main'][1]} genomes"
          + (f"; frame: {dict(frames)}" if data_dir is not None else ""))


if __name__ == "__main__":
    main()
