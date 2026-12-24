"""List the genome regions whose reads are kept from the RNA runs.

  5S        every 5S locus of the three culture genomes (from classify.py),
            with 300 letters on each side, but no more than 50 letters into an
            annotated 16S or 23S rRNA gene (those would bring in millions of
            ordinary rRNA reads).
  RNase P   the annotated RNase P RNA genes, with 300 letters on each side.
  SRP       the annotated signal recognition particle RNA (only the methanogen
            has one annotated) and the candidate regions of CANDIDATES.tsv,
            with 300 letters on each side.

Coordinates are 0-based, end not included. `region_*` is what the read filter
uses; `gene_*` is the gene or candidate itself.

Usage:
    python -I rna_targets.py LOCI.tsv DATA_DIR CANDIDATES.tsv OUT.tsv
"""
import csv
import glob
import gzip
import sys
from pathlib import Path

GENOMES = {"GCA_055385335.1": "HC1", "GCA_055394625.1": "SC1", "GCA_055384915.1": "MC2"}
FLANK = 300
INTO_RRNA = 50
MAX_E = 0.05


def read_gff(data_dir, acc):
    path = glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.gff.gz"))[0]
    out = []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 9 and f[2] in ("rRNA", "RNase_P_RNA", "SRP_RNA"):
                out.append({"contig": f[0], "type": f[2], "start": int(f[3]) - 1,
                            "end": int(f[4]), "strand": f[6], "attr": f[8]})
    return out


def clip(start, end, contig, big_rrna):
    """Region around [start, end) with FLANK on each side, kept out of the
    16S/23S genes except for INTO_RRNA letters."""
    lo, hi = max(0, start - FLANK), end + FLANK
    for r in big_rrna:
        if r["contig"] != contig:
            continue
        if r["end"] <= start and r["end"] - INTO_RRNA > lo:
            lo = r["end"] - INTO_RRNA
        if r["start"] >= end and r["start"] + INTO_RRNA < hi:
            hi = r["start"] + INTO_RRNA
    return lo, hi


def main():
    loci_path, data_dir, cand_path, out_path = sys.argv[1:5]
    rows = []
    gff = {acc: read_gff(data_dir, acc) for acc in GENOMES}
    with open(loci_path, newline="") as fh:
        loci = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["accession"] in GENOMES and float(r["evalue"]) <= MAX_E]
    count = {}
    for r in sorted(loci, key=lambda r: (r["accession"], r["contig"], int(r["start"]))):
        acc, tag = r["accession"], GENOMES[r["accession"]]
        count[acc] = count.get(acc, 0) + 1
        big = [g for g in gff[acc] if g["type"] == "rRNA" and g["end"] - g["start"] > 1000]
        lo, hi = clip(int(r["start"]), int(r["end"]), r["contig"], big)
        rows.append([f"{tag}_5S_{count[acc]}", "5S", acc, r["contig"], lo, hi,
                     r["start"], r["end"], r["strand"], r["call"]])
    for acc, tag in GENOMES.items():
        for g in gff[acc]:
            if g["type"] in ("RNase_P_RNA", "SRP_RNA"):
                kind = "RNaseP" if g["type"] == "RNase_P_RNA" else "SRP"
                rows.append([f"{tag}_{kind}", kind, acc, g["contig"], max(0, g["start"] - FLANK),
                             g["end"] + FLANK, g["start"], g["end"], g["strand"], "annotated"])
    with open(cand_path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s, e = int(r["start"]), int(r["end"])
            rows.append([r["name"], "SRP", r["accession"], r["contig"], max(0, s - FLANK),
                         e + FLANK, s, e, r["strand"], "candidate"])
    with open(out_path, "w", newline="\n") as fh:
        fh.write("name\tkind\taccession\tcontig\tregion_start\tregion_end\tgene_start\tgene_end\tstrand\tsource\n")
        for row in rows:
            fh.write("\t".join(str(v) for v in row) + "\n")
    print(f"{len(rows)} target regions, {sum(r[5] - r[4] for r in rows)} letters")


if __name__ == "__main__":
    main()
