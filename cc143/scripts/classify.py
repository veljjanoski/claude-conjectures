"""Turn the hit tables of scan.py into calls per locus and per genome.

Writes to OUT_DIR, for the hit table NAME.hits.tsv:
  NAME.loci.tsv      every 5S-like locus with its class and warning flags
  NAME.genomes.tsv   one row per genome: the call under the main reading and
                     under every other reading, with the genome's GTDB lineage
                     and quality figures
  NAME.summary.tsv   counts per reading and group

Usage:
    python -I classify.py LIST.tsv HITS_PREFIX OUT_DIR [LIST2.tsv ...]

HITS_PREFIX is the OUT_PREFIX given to scan.py. Further lists add genomes that
are not in LIST.tsv (the named genomes); they get the group "named".
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fives  # noqa: E402
import scan   # noqa: E402

INTS = ["contig_len", "start", "end", "hmm_from", "hmm_to", "room_before", "room_after"]

# Readings of the page's rule. "main" is this re-run's reading; the others
# change one choice each.
READINGS = {
    "main": {},
    "as_written": {"join": False, "guards": False},   # the page's sentence, nothing added
    "no_joining": {"join": False},
    "no_guard": {"guards": False},
    "bits20": {"min_bits": 20.0},
    "bits30": {"min_bits": 30.0},
    "bits40": {"min_bits": 40.0},
    "a30": {"a_min": 30},
    "a50": {"a_min": 50},
    "b4": {"b_min": 4},
    "b12": {"b_min": 12},
    "e_1e-3": {"max_e": 1e-3},
    "e_1": {"max_e": 1.0},
    "any_position": {"any_position": True},
    "whole_genes": {"min_covered": 100},   # near-complete genes only (100 of 120 positions)
    "no_contig_ends": {"no_edge": True},   # leave out loci at a contig end
    "strong_pieces": {"strong_only": True},  # join only pieces with E <= 0.05
}


def load_hits(prefix):
    """{accession: [hit, ...]} and {accession: status} from scan.py's tables."""
    hits = defaultdict(list)
    with open(prefix + ".hits.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for k in INTS:
                r[k] = int(r[k])
            r["bits"], r["evalue"] = float(r["bits"]), float(r["evalue"])
            r["positions"] = scan.unranges(r["positions"])
            hits[r["accession"]].append(r)
    status = {}
    with open(prefix + ".genomes.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            status[r["accession"]] = r["status"]
    return hits, status


def genome_call(hits, L, join=True, min_covered=0, no_edge=False, strong_only=False, **rule):
    """The genome's call under one reading. `min_covered` leaves out loci that
    line up with fewer 5S positions (fragments); `no_edge` leaves out loci
    within fives.EDGE letters of a contig end or gap; `strong_only` uses only
    hits with E-value at most 0.05, so that no weaker piece can be joined to
    a gene."""
    if strong_only:
        hits = [h for h in hits if h["evalue"] <= fives.MAX_E]
    loci = fives.chain(hits, L, join)
    if no_edge:
        loci = [x for x in loci if "edge" not in fives.flags(x, loci)]
    if min_covered:
        loci = [x for x in loci if x["covered"] >= min_covered]
    return fives.call_genome(loci, L, **rule)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    listing, prefix, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    name = Path(prefix).name
    hits, status = load_hits(prefix)
    info = {r["accession"]: r for r in read_tsv(listing)}
    for extra in sys.argv[4:]:
        for r in read_tsv(extra):
            info.setdefault(r["accession"], dict(r, group="named"))
    accs = sorted(a for a in status if a in info)
    L = 120

    loci_cols = ["accession", "group", "class", "order", "contig", "contig_len", "strand",
                 "start", "end", "length", "n_pieces", "bits", "bits_sum", "evalue",
                 "first", "last", "a", "b", "c5", "d", "covered", "repeat",
                 "room_before", "room_after", "call", "flags", "seq",
                 "flank_before", "flank_after"]
    gen_cols = (["accession", "group", "phylum", "class", "order", "family", "genus",
                 "species", "status", "loci", "permuted_loci", "best_bits", "break_first",
                 "permuted_flags", "low_loci", "tandem_loci"]
                + list(READINGS)
                + ["checkm2_completeness", "checkm2_contamination", "contig_count",
                   "n50_contigs", "genome_size", "ncbi_assembly_level", "lsu_5s_count"])
    counts = {r: Counter() for r in READINGS}
    with open(out / f"{name}.loci.tsv", "w", newline="\n") as lf, \
            open(out / f"{name}.genomes.tsv", "w", newline="\n") as gf:
        lf.write("\t".join(loci_cols) + "\n")
        gf.write("\t".join(gen_cols) + "\n")
        for acc in accs:
            g = info[acc]
            loci = fives.chain(hits.get(acc, []), L)
            perm = []
            classes = Counter()
            for loc in loci:
                call = fives.call_locus(loc, L)
                classes[call] += 1
                fl = fives.flags(loc, loci)
                if call == "permuted":
                    perm.append((loc, fl))
                row = dict(loc, accession=acc, group=g["group"], **{"class": g.get("class", "")},
                           order=g.get("order", ""), length=loc["end"] - loc["start"],
                           call=call, flags=",".join(fl), evalue=f"{loc['evalue']:.3g}")
                lf.write("\t".join(str(row.get(c, "")) for c in loci_cols) + "\n")
            best = max(perm, key=lambda x: x[0]["bits"]) if perm else None
            row = dict(g, status=status[acc], loci=sum(classes.values()) - classes["weak"],
                       permuted_loci=len(perm),
                       best_bits=best[0]["bits"] if best else "",
                       break_first=best[0]["first"] if best else "",
                       # a flag is listed only if every permuted locus of the genome has it
                       permuted_flags=",".join(sorted(
                           set.intersection(*[set(f) for _, f in perm]))) if perm else "",
                       low_loci=classes["low"], tandem_loci=classes["tandem"])
            for reading, rule in READINGS.items():
                row[reading] = genome_call(hits.get(acc, []), L, **rule)
                counts[reading][(g["group"], row[reading])] += 1
            gf.write("\t".join(str(row.get(c, "")) for c in gen_cols) + "\n")

    groups = sorted({info[a]["group"] for a in accs})
    with open(out / f"{name}.summary.tsv", "w", newline="\n") as fh:
        fh.write("reading\tgroup\tgenomes\tdetected\tpermuted\tof_them_both\tordinary_only\tnot_detected\n")
        for reading in READINGS:
            for grp in groups:
                c = {k[1]: v for k, v in counts[reading].items() if k[0] == grp}
                perm = c.get("permuted", 0) + c.get("both", 0)
                det = perm + c.get("ordinary", 0)
                fh.write(f"{reading}\t{grp}\t{sum(c.values())}\t{det}\t{perm}\t{c.get('both', 0)}"
                         f"\t{c.get('ordinary', 0)}\t{c.get('not_detected', 0)}\n")
    for grp in groups:
        c = {k[1]: v for k, v in counts["main"].items() if k[0] == grp}
        perm = c.get("permuted", 0) + c.get("both", 0)
        print(f"{name} main {grp}: permuted {perm} of {perm + c.get('ordinary', 0)} "
              f"with a 5S gene ({sum(c.values())} genomes)")


if __name__ == "__main__":
    main()
