"""Compare the second implementation (recount.py, written from
recount_spec.md without sight of the other scripts) with the first.

Genomes:   the call of every genome (permuted, both, ordinary, not_detected)
           from classify.py's main reading against recount's call.
Junctions: for every junction word recount found, the reads the first
           program lays across the same junction with at least 15 letters on
           each side (the word's length), per run.

Writes to OUT_DIR:
  recount_genomes.tsv        group x first call x second call, with counts
  recount_carriers.tsv       genomes with a permuted gene by either program
  recount_disagreements.tsv  the genomes on which the two differ
  recount_junctions.tsv      junction by junction

Usage:
    python -I compare_recount.py CALLS.genomes.tsv RECOUNT.tsv TARGETS.tsv RNA_DIR OUT_DIR DATA_DIR
RNA_DIR holds RUN.reads.tsv.gz, RUN.regions.tsv (first program) and
RUN.recount.tsv (second program) for every run.
"""
import csv
import glob
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fives           # noqa: E402
import junction_stats  # noqa: E402
import scan            # noqa: E402

WORD_SIDE = 15
EDGE = 10


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, header, rows):
    with open(path, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(v) for v in row) + "\n")


def offsets(targets, regions):
    """{target name: (merged region name, letters to add to a position counted
    from the target's own region start to get the merged region's position)}."""
    out = {}
    for t in targets:
        for r in regions:
            if r["accession"] != t["accession"] or r["contig"] != t["contig"] \
                    or r["strand"] != t["strand"]:
                continue
            if int(r["start"]) <= int(t["region_start"]) and int(t["region_end"]) <= int(r["end"]):
                if t["strand"] == "+":
                    shift = int(t["region_start"]) - int(r["start"])
                else:
                    shift = int(r["end"]) - int(t["region_end"])
                out[t["name"]] = (r["region"], shift)
    return out


def main():
    calls_path, recount_path, targets_path, rna_dir, out, data_dir = sys.argv[1:7]
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)

    mine = {r["accession"]: r for r in read_tsv(calls_path)}
    theirs = {r["accession"]: r for r in read_tsv(recount_path)}
    # is every permuted locus of the second program within EDGE letters of a
    # contig end or of a gap of unknown letters? (read from the genome itself)
    at_end, genome = {}, {}
    for x in read_tsv(recount_path.replace(".tsv", ".loci.tsv")):
        if x["kind"] != "permuted":
            continue
        acc = x["accession"]
        if acc not in genome:
            genome = {acc: dict(fives.read_fasta(scan.genome_path(data_dir, acc)))}
        seq = genome[acc][x["contig"]]
        a, b = int(x["start"]), int(x["end"])
        edge = (a <= EDGE or b >= len(seq) - EDGE
                or "N" in seq[max(0, a - EDGE):a].upper() or "N" in seq[b:b + EDGE].upper())
        at_end[acc] = at_end.get(acc, True) and edge
    carrier = ("permuted", "both")
    table, rows, carriers = Counter(), [], Counter()
    for acc, m in sorted(mine.items()):
        t = theirs.get(acc)
        second = t["call"] if t else "missing"
        table[(m["group"], m["main"], second)] += 1
        first_edge = "edge" in m["permuted_flags"].split(",")
        second_edge = at_end.get(acc, False)
        one, two = m["main"] in carrier, second in carrier
        g = m["group"]
        carriers[(g, "first program")] += one
        carriers[(g, "second program")] += two
        carriers[(g, "both programs")] += one and two
        carriers[(g, "first program only")] += one and not two
        carriers[(g, "second program only")] += two and not one
        carriers[(g, "first program, not only at a contig end")] += one and not first_edge
        carriers[(g, "second program, not only at a contig end")] += two and not second_edge
        carriers[(g, "genomes")] += 1
        if second != m["main"]:
            rows.append([acc, g, m["class"], m["main"], second, m["best_bits"],
                         m["break_first"], m["permuted_flags"], m["any_position"],
                         t["best_bits"] if t else "", t["break_position"] if t else "",
                         "yes" if second_edge else ""])
    write(out / "recount_genomes.tsv", ["group", "first_program", "second_program", "genomes"],
          [list(k) + [n] for k, n in sorted(table.items())])
    write(out / "recount_carriers.tsv", ["group", "genomes_with_a_permuted_gene_by", "genomes"],
          [list(k) + [n] for k, n in sorted(carriers.items())])
    write(out / "recount_disagreements.tsv",
          ["accession", "group", "class", "first_program", "second_program", "first_bits",
           "first_break", "first_flags", "first_any_position_reading", "second_bits",
           "second_break", "second_only_at_contig_end"], rows)
    same = sum(n for (g, a, b), n in table.items() if a == b)
    print(f"genomes: {same} of {sum(table.values())} get the same call")

    targets = read_tsv(targets_path)
    jrows = []
    for path in sorted(glob.glob(str(Path(rna_dir) / "*.recount.tsv"))):
        run = Path(path).name.split(".")[0]
        regions = read_tsv(Path(rna_dir) / f"{run}.regions.tsv")
        off = offsets(targets, regions)
        counts = Counter()
        for row in junction_stats.read_rows(Path(rna_dir) / f"{run}.reads.tsv.gz"):
            seen = set()
            for d, a, before, after in junction_stats.big_jumps(row):
                if before >= WORD_SIDE and after >= WORD_SIDE:
                    seen.add((row["region"], d, a))
            for key in seen:
                counts[key] += 1
        refs = {r["region"]: r["ref"] for r in regions}
        used = set()
        for r in read_tsv(path):
            region, shift = off[r["target"]]
            d, a = int(r["d"]) + shift, int(r["a"]) + shift
            # the same junction can be written at several places when the
            # letters repeat; the first program names it by the leftmost one
            ref = refs[region]
            while 0 < d <= len(ref) and 0 < a <= len(ref) and ref[d - 1] == ref[a - 1]:
                d, a = d - 1, a - 1
            key = (region, d, a)
            if key in used:
                continue
            used.add(key)
            jrows.append([run, r["target"], r["kind"], r["d"], r["a"], key[1], key[2],
                          r["reads"], counts.get(key, 0)])
        # junctions the first program sees inside the second program's
        # windows (within 15 letters of a 5S gene's end and of a 5S gene's
        # start) that the second did not list
        genes = {}
        for r in regions:
            if r["kind"] == "5S":
                genes[r["region"]] = [tuple(int(x) for x in g.split(":")[1].split("-"))
                                      for g in r["genes"].split(";")]
        for key, n in sorted(counts.items(), key=lambda kv: -kv[1]):
            region, d, a = key
            inside = any(abs(d - e1) <= WORD_SIDE and abs(a - s2) <= WORD_SIDE
                         for _, e1 in genes.get(region, []) for s2, _ in genes.get(region, []))
            if key not in used and inside:
                jrows.append([run, region, "only_first_program", "", "", d, a, 0, n])
    write(out / "recount_junctions.tsv",
          ["run", "target", "kind", "d", "a", "d_in_merged_region", "a_in_merged_region",
           "reads_second_program", "reads_first_program"], jrows)
    both = [(int(r[7]), int(r[8])) for r in jrows]
    print(f"junctions: {len(both)} rows; reads second program {sum(x for x, _ in both)}, "
          f"first program {sum(y for _, y in both)}")


if __name__ == "__main__":
    main()
