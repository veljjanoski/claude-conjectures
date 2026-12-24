"""Build the genome lists of the re-run from GTDB release 232.

The page: "GTDB R232 genomes of 400 Asgard archaea (one per species) and
3,856 other archaea (two per genus, 24 phyla)". This script reads GTDB's
archaeal table and writes

  scan_set.tsv   every Asgard species representative (group "asgard") and, for
                 every genus of the other phyla, up to two species
                 representatives drawn with a fixed seed (group "other").
  small_set.tsv  the start-small subset: the named genomes, 40 Asgard and 40
                 other genomes drawn with the same seed.
  full_set.tsv   scan_set.tsv plus the named genomes that are not in it
                 (group "named"): everything that is searched.

The page does not say which two genomes per genus it took, so the "other"
list need not be the page's.

Usage:
    python -I build_listing.py ar53_metadata_r232.tsv.gz NAMED.tsv OUT_DIR
"""
import csv
import gzip
import random
import sys
from pathlib import Path

SEED = 143
ASGARD = "p__Asgardarchaeota"
PER_GENUS = 2
KEEP = ["checkm2_completeness", "checkm2_contamination", "contig_count",
        "n50_contigs", "genome_size", "ncbi_assembly_level", "lsu_5s_count",
        "ncbi_genome_category"]
RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]


def read_table(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tidy(row, group):
    tax = [t.split("__", 1)[1] for t in row["gtdb_taxonomy"].split(";")]
    out = {"accession": row["accession"].split("_", 1)[1], "group": group}
    out.update(zip(RANKS[1:], tax[1:]))
    out.update({k: row[k] for k in KEEP})
    return out


def choose(rows, seed=SEED, per_genus=PER_GENUS):
    """Asgard: every species representative. Others: up to `per_genus` per
    genus, drawn at random (fixed seed) from the accession-sorted list."""
    reps = sorted((r for r in rows if r["gtdb_representative"] == "t"),
                  key=lambda r: r["accession"].split("_", 1)[1])
    asgard = [tidy(r, "asgard") for r in reps if f";{ASGARD};" in r["gtdb_taxonomy"]]
    by_genus = {}
    for r in reps:
        if f";{ASGARD};" not in r["gtdb_taxonomy"]:
            by_genus.setdefault(r["gtdb_taxonomy"].rsplit(";", 1)[0], []).append(r)
    rng = random.Random(seed)
    other = []
    for genus in sorted(by_genus):
        members = by_genus[genus]
        picked = members if len(members) <= per_genus else rng.sample(members, per_genus)
        other.extend(tidy(r, "other") for r in picked)
    other.sort(key=lambda r: r["accession"])
    return asgard, other


def write(path, rows, cols):
    with open(path, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def main():
    meta, named_path, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    asgard, other = choose(read_table(meta))
    cols = ["accession", "group"] + RANKS[1:] + KEEP
    write(out / "scan_set.tsv", asgard + other, cols)

    with open(named_path, newline="", encoding="utf-8") as fh:
        named = list(csv.DictReader(fh, delimiter="\t"))
    rng = random.Random(SEED + 1)
    small = [{"accession": r["accession"], "group": "named"} for r in named]
    have = {r["accession"] for r in small}
    for pool in (asgard, other):
        cand = [r for r in pool if r["accession"] not in have]
        small.extend(sorted(rng.sample(cand, 40), key=lambda r: r["accession"]))
    write(out / "small_set.tsv", small, ["accession", "group"])
    in_scan = {r["accession"] for r in asgard + other}
    full = asgard + other + [{"accession": r["accession"], "group": "named"}
                             for r in named if r["accession"] not in in_scan]
    write(out / "full_set.tsv", full, ["accession", "group"])
    genera = len({(r["phylum"], r["class"], r["order"], r["family"], r["genus"]) for r in other})
    print(f"asgard {len(asgard)}  other {len(other)} in {genera} genera, "
          f"{len({r['phylum'] for r in other})} phyla  small {len(small)}")


if __name__ == "__main__":
    main()
