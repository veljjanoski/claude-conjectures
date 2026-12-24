"""Are the circles' junctions present in the cultures' genome assemblies?

The page: "The junctions are absent from both strains' complete genome
assemblies". For each circle found by junction_stats.py this looks for the
junction word (the last LETTERS letters of the circle followed by its first
LETTERS letters) on both strands of every contig of the three culture
genomes, with no mismatch allowed. As a check that the search can find
something, a word of the same length from inside the circle is counted too.

Usage:
  python -I junction_in_genome.py RNA_CIRCLES.tsv CULTURE_GENOMES.tsv DATA_DIR OUT.tsv
"""
import csv
import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fives  # noqa: E402

LETTERS = [15, 20]          # letters taken on each side of the junction


def occurrences(word, contigs):
    """Number of places, counting both strands, where `word` occurs exactly."""
    rc = fives.revcomp(word)
    n = 0
    for _, seq in contigs:
        for w in {word, rc}:
            i = seq.find(w)
            while i >= 0:
                n += 1
                i = seq.find(w, i + 1)
    return n


def words(circle, k):
    """(junction word, a word of the same length from inside the circle)."""
    mid = len(circle) // 2
    return circle[-k:] + circle[:k], circle[mid - k:mid + k]


def main():
    circles_path, genomes_path, data_dir, out_path = sys.argv[1:5]
    with open(circles_path, newline="") as fh:
        circles = [r for r in csv.DictReader(fh, delimiter="\t") if r["circle_length"].isdigit()]
    with open(genomes_path, newline="") as fh:
        accessions = [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
    genomes = {}
    for acc in accessions:
        (path,) = glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.fna.gz"))
        genomes[acc] = fives.read_fasta(path)
    with open(out_path, "w", newline="\n") as fh:
        fh.write("gene\tletters_each_side\tgenome\tjunction_word\tplaces_junction_word\t"
                 "places_word_inside_circle\n")
        for c in circles:
            for k in LETTERS:
                junction, inside = words(c["circle_sequence"], k)
                for acc in accessions:
                    fh.write(f"{c['gene']}\t{k}\t{acc}\t{junction}\t"
                             f"{occurrences(junction, genomes[acc])}\t"
                             f"{occurrences(inside, genomes[acc])}\n")
    print("wrote", out_path)


if __name__ == "__main__":
    main()
