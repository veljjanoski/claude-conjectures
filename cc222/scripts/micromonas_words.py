"""Words for the splicing control: introns of the alga Micromonas commoda.

For every intron of every annotated mRNA (GFF exons), three 30-letter words:
    spliced     last 15 letters of the exon before + first 15 of the exon after
    unspliced5  last 15 letters of the exon before + first 15 of the intron
    unspliced3  last 15 letters of the intron + first 15 of the exon after
all written in the direction of the gene. A read that holds the first comes
from a spliced RNA; one that holds the second or third comes from DNA or from
RNA that still has the intron.

Writes OUT_PREFIX.introns.tsv and OUT_PREFIX.words.txt (the words and their
reverse complements, for stream_reads.py).

Usage:
    python -I micromonas_words.py GENOME.fna.gz ANNOTATION.gff.gz OUT_PREFIX
"""
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import hairpin  # noqa: E402

HALF = 15
MIN_INTRON = 40


def main():
    fna, gff, prefix = sys.argv[1:4]
    seqs = dict(hairpin.read_fasta(fna))
    exons = {}
    with gzip.open(gff, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "exon":
                continue
            attr = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            parent = attr.get("Parent", "")
            if not parent.startswith("rna-"):
                continue
            exons.setdefault((p[0], p[6], parent), []).append((int(p[3]), int(p[4])))
    seen, rows, words = set(), [], set()
    for (contig, strand, parent), ex in sorted(exons.items()):
        ex.sort()
        seq = seqs[contig]
        for (s1, e1), (s2, e2) in zip(ex, ex[1:]):
            i_start, i_end = e1 + 1, s2 - 1                 # 1-based intron
            if i_end - i_start + 1 < MIN_INTRON or (contig, i_start, i_end) in seen:
                continue
            if e1 - s1 + 1 < HALF or e2 - s2 + 1 < HALF:
                continue
            seen.add((contig, i_start, i_end))
            up = seq[e1 - HALF:e1]                           # end of the left exon
            down = seq[s2 - 1:s2 - 1 + HALF]                 # start of the right exon
            in5 = seq[i_start - 1:i_start - 1 + HALF]
            in3 = seq[i_end - HALF:i_end]
            spliced, left, right = up + down, up + in5, in3 + down
            if strand == "-":
                spliced, left, right = (hairpin.revcomp(spliced), hairpin.revcomp(right),
                                        hairpin.revcomp(left))
            trio = (spliced, left, right)
            if any(set(w) - set("ACGT") for w in trio):
                continue
            rows.append((f"{contig}:{i_start}-{i_end}", strand, parent, i_end - i_start + 1) + trio)
            for w in trio:
                words.add(w)
                words.add(hairpin.revcomp(w))
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    with open(prefix + ".introns.tsv", "w", newline="\n") as fh:
        fh.write("intron\tstrand\tmrna\tlength\tspliced\tunspliced5\tunspliced3\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(prefix + ".words.txt", "w", newline="\n") as fh:
        for w in sorted(words):
            fh.write(w + "\n")
    print(f"{len(rows)} introns, {len(words)} words")


if __name__ == "__main__":
    main()
