"""Predict the proteins of the reference genome (the page's queries).

The page: "with 1,352 predicted proteins of the reference strain HTCC1062
(GCF_000012345.1) as queries". Prodigal (here through pyrodigal) predicts
exactly 1,352 genes on that genome, so its proteins are used, named by their
order on the chromosome: g0001 ... g1352 (the page's "HTCC1062 gene 484").

Writes OUT.faa and OUT.tsv (gene, start, end, strand, length in amino acids,
and the RefSeq product of the annotated gene it overlaps most).

Usage:
    python -I make_queries.py GENOME.fna.gz ANNOTATION.gff.gz OUT_PREFIX
"""
import gzip
import sys
from pathlib import Path
from urllib.parse import unquote

import pyrodigal

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
from hairpin import read_fasta  # noqa: E402


def read_cds(gff_path):
    out = []
    with gzip.open(gff_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            attr = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            out.append((int(p[3]), int(p[4]), p[6], attr.get("gene", ""),
                        unquote(attr.get("product", "")), attr.get("locus_tag", attr.get("Parent", ""))))
    return out


def main():
    fna, gff, prefix = sys.argv[1:4]
    contigs = list(read_fasta(fna))
    if len(contigs) != 1:
        sys.exit("expected one contig in the reference genome")
    seq = contigs[0][1]
    finder = pyrodigal.GeneFinder()
    finder.train(seq.encode("ascii"))
    genes = finder.find_genes(seq.encode("ascii"))
    cds = read_cds(gff)
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    with open(prefix + ".faa", "w", newline="\n") as faa, \
            open(prefix + ".tsv", "w", newline="\n", encoding="utf-8") as tsv:
        tsv.write("gene\tstart\tend\tstrand\taa\trefseq_gene\trefseq_product\trefseq_locus\n")
        for i, g in enumerate(genes, 1):
            prot = g.translate().rstrip("*")
            name = f"g{i:04d}"
            faa.write(f">{name}\n{prot}\n")
            best, best_ov = ("", "", ""), 0
            for s, e, strand, gene, product, locus in cds:
                ov = min(e, g.end) - max(s, g.begin) + 1
                if ov > best_ov and (strand == "+") == (g.strand == 1):
                    best, best_ov = (gene, product, locus.replace("gene-", "")), ov
            tsv.write("\t".join(map(str, (name, g.begin, g.end, "+" if g.strand == 1 else "-",
                                          len(prot)) + best)) + "\n")
    print(f"{len(genes)} proteins")


if __name__ == "__main__":
    main()
