"""Look for split genes in one genome without asking for a hairpin.

Every reference protein is searched against the whole genome with tblastn
(E-value 0.001). A gene is listed as split when two of its hits lie on the
same strand, in protein order, at most 15 amino acids apart in the protein,
with 15 to 200 more letters of DNA between them than the protein accounts
for. The table has one row per reference gene: its best hit, how much of the
protein that hit covers, and any split.

Usage:
    python -I split_genes.py TBLASTN QUERIES.faa GENES.tsv GENOME.fna.gz OUT.tsv
"""
import csv
import gzip
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import inserts  # noqa: E402


def main():
    tblastn, queries, genes_path, genome, out = sys.argv[1:6]
    tblastn = inserts.exe_path(tblastn)
    with open(genes_path, newline="", encoding="utf-8") as fh:
        genes = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with tempfile.TemporaryDirectory() as tmp:
        fna = Path(tmp) / "genome.fna"
        with gzip.open(genome, "rb") as src, open(fna, "wb") as dst:
            dst.write(src.read())
        res = subprocess.run([tblastn, "-query", queries, "-subject", str(fna), "-db_gencode", "11",
                              "-evalue", "1e-3", "-outfmt", "6 qseqid sseqid bitscore qstart qend sstart send"],
                             capture_output=True, text=True, check=True)
    hits = defaultdict(list)
    for line in res.stdout.splitlines():
        q, s, bits, qs, qe, ss, se = line.split("\t")
        hits[q].append((float(bits), int(qs), int(qe), s, int(ss), int(se)))
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("gene\tproduct\tamino_acids\thits\tbest_bits\tbest_hit_from\tbest_hit_to\tsplits\n")
        for g in sorted(genes):
            hs = sorted(hits.get(g, []), reverse=True)
            splits = []
            for a in hs:
                for b in hs:
                    if a[1] >= b[1] or a[3] != b[3]:
                        continue
                    sa, sb = (1 if a[5] > a[4] else -1), (1 if b[5] > b[4] else -1)
                    if sa != sb:
                        continue
                    gap_dna = (b[4] - a[5] - 1) if sa == 1 else (a[5] - b[4] - 1)
                    gap_aa = b[1] - a[2] - 1
                    extra = gap_dna - 3 * gap_aa
                    if abs(gap_aa) <= 15 and 15 <= extra <= 200:
                        splits.append(f"{extra} letters after amino acid {a[2]} ({a[0]:.0f} and {b[0]:.0f} bits)")
            best = hs[0] if hs else ("", "", "")
            fh.write("\t".join(map(str, (g, genes[g]["refseq_product"], genes[g]["aa"], len(hs), best[0],
                                         best[1], best[2], "; ".join(splits)))) + "\n")
    print(f"{sum(1 for g in genes if hits.get(g))} of {len(genes)} proteins have a hit")


if __name__ == "__main__":
    main()
