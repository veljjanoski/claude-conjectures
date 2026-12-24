"""Find each repeat locus of a representative genome in the other genomes of
its species, and record the repeat length there.

Loci (taken from PREFIX_repeats.tsv):
  role "gene"     any repeat (15+ letters) within 10 kb of the gene, and every
                  AAG/AAGC repeat elsewhere in a genome with the gene
  role "control"  every AAG/AAGC repeat (15+) in a genome without the gene

For every locus, the representative's own copy and the copy found in each
listed genome of the same species (strains.py) are written, with the 150
letters on each side, so that copies can later be compared pair by pair.

Usage:
    python -I strain_copies.py STRAINS.tsv PREFIX DATA_DIR OUT.tsv WORKERS
Needs gene_hits.tsv for the strain genomes too (scan_genomes.py, find_gene.py),
to record whether each of them carries the gene: genome_has_gene is "main"
(a copy passing the main rule), "loose" (only a partial match) or "none".
Also writes OUT_log.tsv: how many loci and copies were left out, and why.
"""
import csv
import os
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genedef  # noqa: E402
import ssr  # noqa: E402
import strains  # noqa: E402
from scan_genomes import read_fasta  # noqa: E402

TARGET = ("AAG", "AAGC")
COLUMNS = ["locus", "role", "representative", "unit_class", "period", "site", "distance_main",
           "coding", "ref_length", "genome", "is_representative", "genome_has_gene",
           "contig", "strand", "start", "end", "length", "pure", "mismatches_to_ref",
           "candidates", "left", "right"]


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load(data_dir, acc):
    files = sorted((Path(data_dir) / "genomes" / acc).glob("*_genomic.fna.gz"))
    return read_fasta(files[0]) if len(files) == 1 else None


def has_gene(data_dir, acc):
    path = Path(data_dir) / "work" / acc / "gene_hits.tsv"
    if not path.exists():
        return ""
    best = {genedef.best_rule(h) for h in read(path)}
    return "main" if best & {"strict", "main"} else "loose" if "loose" in best else "none"


def one_species(job):
    rep, members, loci, data_dir = job
    rows, log = [], Counter()
    contigs = load(data_dir, rep)
    if contigs is None:
        log["representatives without a sequence file"] += 1
        return rows, log
    by_name = dict(contigs)
    refs = []
    for r in loci:
        seq = by_name[r["contig"]]
        start, end = int(r["start"]), int(r["end"])
        left, right = seq[max(0, start - strains.FLANK):start], seq[end:end + strains.FLANK]
        if len(left) < strains.FLANK or len(right) < strains.FLANK or "N" in left + right:
            log["loci left out: less than 150 letters to a contig end, or N in a flank"] += 1
            continue
        log["loci followed"] += 1
        refs.append((r, left, right))
        rows.append(row_for(r, rep, rep, 1, has_gene(data_dir, rep),
                            dict(contig=r["contig"], strand="+", start=start, end=end,
                                 tract=seq[start:end], left=left, right=right, mismatches=0,
                                 pure=True, candidates=1)))
    for m in members:
        other = load(data_dir, m)
        if other is None:
            log["other genomes without a sequence file"] += 1
            continue
        log["other genomes searched"] += 1
        flag = has_gene(data_dir, m)
        if flag == "":
            log["other genomes without a gene search"] += 1
        for r, left, right in refs:
            copy = strains.find_copy(other, left, right, int(r["period"]), r["class"])
            if copy is None:
                log["locus not found in an other genome"] += 1
            else:
                log["locus found in an other genome"] += 1
                log["of them: repeat not an exact run of the unit"] += not copy["pure"]
                log["of them: more than one possible place"] += copy["candidates"] > 1
                rows.append(row_for(r, rep, m, 0, flag, copy))
    return rows, log


def row_for(r, rep, genome, is_rep, flag, copy):
    locus = f"{rep}|{r['contig']}|{r['start']}"
    site = int(ssr.has_site(ssr.decode_sites(r["sites"]), 0, 3))
    return [locus, r["_role"], rep, r["class"], r["period"], site, r["distance_main"], r["coding"],
            r["length"], genome, is_rep, flag, copy["contig"], copy["strand"], copy["start"],
            copy["end"], len(copy["tract"]), int(copy["pure"]), copy["mismatches"],
            copy["candidates"], copy["left"], copy["right"]]


def main():
    strain_path, prefix, data_dir, out_path, workers = sys.argv[1:6]
    members = defaultdict(list)
    role = {}
    for r in read(strain_path):
        members[r["representative"]].append(r["accession"])
        role[r["representative"]] = r["role"]
    loci = defaultdict(list)
    for r in read(prefix + "_repeats.tsv"):
        rep = r["accession"]
        if rep not in role:
            continue
        near = r["distance_main"] != "" and int(r["distance_main"]) <= 10000
        if role[rep] == "gene" and (near or r["class"] in TARGET):
            r["_role"] = "gene"
        elif role[rep] == "control" and r["class"] in TARGET:
            r["_role"] = "control"
        else:
            continue
        loci[rep].append(r)
    jobs = [(rep, members[rep], loci[rep], data_dir) for rep in sorted(loci)]
    n, total = 0, Counter()
    with open(out_path, "w", newline="\n") as fh, ProcessPoolExecutor(int(workers)) as ex:
        fh.write("\t".join(COLUMNS) + "\n")
        for rows, log in ex.map(one_species, jobs, chunksize=1):
            total.update(log)
            for row in rows:
                fh.write("\t".join(str(x) for x in row) + "\n")
                n += 1
    with open(out_path[:-4] + "_log.tsv", "w", newline="\n") as fh:
        fh.write("what\tcount\n")
        fh.write(f"species\t{len(jobs)}\n")
        for k, v in total.items():
            fh.write(f"{k}\t{v}\n")
    print(f"{len(jobs)} species, {sum(len(v) for v in loci.values())} loci, {n} copies written")
    for k, v in total.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
