"""Short DNA words for pulling contigs of chosen genes out of metagenome
assemblies (logan_contigs.py).

The words are every WORD-letter stretch, every STEP letters and on both
strands, of
  - each distinct coding sequence in the given allele tables (alleles.py), and
  - each window (make_words.py) whose gene is one of GENES.

Usage:
    python -I allele_words.py OUT.txt GENE[,GENE...] ALLELES.tsv[,...] WINDOWS.tsv[,...]
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import hairpin  # noqa: E402

WORD = 20
STEP = 4


def main():
    out_path, genes, allele_paths, window_paths = sys.argv[1:5]
    genes = set(genes.split(","))
    texts = set()
    for path in allele_paths.split(","):
        with open(path, newline="", encoding="utf-8") as fh:
            texts |= {r["cds"] for r in csv.DictReader(fh, delimiter="\t")}
    n_alleles = len(texts)
    for path in window_paths.split(","):
        with open(path, newline="", encoding="utf-8") as fh:
            texts |= {r["window"] for r in csv.DictReader(fh, delimiter="\t") if r["gene"] in genes}
    words = set()
    for t in texts:
        for text in (t, hairpin.revcomp(t)):
            for i in range(0, len(text) - WORD + 1, STEP):
                w = text[i:i + WORD]
                if set(w) <= set("ACGT"):
                    words.add(w)
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="\n") as fh:
        for w in sorted(words):
            fh.write(w + "\n")
    print(f"{n_alleles} coding sequences, {len(texts) - n_alleles} windows, {len(words)} words")


if __name__ == "__main__":
    main()
