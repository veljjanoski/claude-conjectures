"""Two small genome lists made from other lists.

    python -I make_sets.py newer NCBI_RAW.tsv OUT.tsv
        The newer genomes: every GenBank (GCA) assembly of ncbi_listing.py's
        table whose status is "current", with a column role = newer.

    python -I make_sets.py gc_subset SAR11_ALL.tsv GENOME_COUNTS.tsv OUT.tsv
        The genomes for the search without the G-C filter: every GTDB SAR11
        genome with a call (GENOME_COUNTS.tsv of call_loci.py) and as many
        others, drawn with a fixed seed, as bring the list to 100.
"""
import csv
import random
import sys

SEED = 222
SUBSET = 100


def read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, cols, rows):
    with open(path, "w", newline="\n", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "genomes")


def main():
    if sys.argv[1] == "newer":
        rows = read(sys.argv[2])
        keep = [dict(r, role="newer") for r in rows if r["accession"].startswith("GCA") and r["status"] == "current"]
        write(sys.argv[3], list(rows[0].keys()) + ["role"], keep)
    elif sys.argv[1] == "gc_subset":
        rows = read(sys.argv[2])
        calls = {r["genome"]: int(r["inserts"]) for r in read(sys.argv[3])}
        car = [r for r in rows if calls[r["accession"]] > 0]
        rest = sorted((r for r in rows if calls[r["accession"]] == 0), key=lambda r: r["accession"])
        pick = car + random.Random(SEED).sample(rest, SUBSET - len(car))
        write(sys.argv[4], list(rows[0].keys()), sorted(pick, key=lambda r: r["accession"]))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
