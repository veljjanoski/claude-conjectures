"""Like-for-like control: is the repeat-plus-half-site combination a property
of the genes that carry the repeats, wherever they occur?

Query genes are the predicted genes that contain an AAG/AAGC repeat (20+
letters) with a half-site within 5 kb of the nuclease gene ("repeat-bearing
genes"). The query genes have the combination by definition and are listed
apart. Their homologs are sought among all predicted proteins of every
genome of the listing with MMseqs2 (at least 30% identity over at least 60% of
the query, E-value 1e-5 or better). The region of a homolog is the gene plus
1.5 kb on each side. For each region the script records whether it holds an
AAG/AAGC repeat of 20+ letters, and whether one of them has a half-site.

The page did this with DIAMOND blastx and with "sensor" genes defined by Pfam
signalling domains; here the query genes are taken directly from the loci.

Usage:
    python -I homolog_regions.py LIST.tsv PREFIX DATA_DIR MMSEQS TMP_DIR
Writes PREFIX_homolog_summary.tsv (all regions, counted by place) and
PREFIX_homolog_regions.tsv (one row per query gene and per homolog region
that holds a repeat).
"""
import csv
import gzip
import os
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ssr  # noqa: E402

TARGET = ("AAG", "AAGC")
PAD = 1500


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def proteins_of(data_dir, acc):
    name, seq = None, []
    with gzip.open(Path(data_dir) / "work" / acc / "proteins.faa.gz", "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def main():
    listing, prefix, data_dir, mmseqs, tmp = sys.argv[1:6]
    tmp = Path(tmp).resolve()
    tmp.mkdir(parents=True, exist_ok=True)
    if Path(mmseqs).exists():
        mmseqs = str(Path(mmseqs).resolve())
    genomes = {g["accession"]: g for g in read(prefix + "_genomes.tsv")}
    role = {a: "gene" if int(g["copies_main"]) > 0 else "control" if int(g["copies_loose"]) == 0
            else "fragment" for a, g in genomes.items()}
    accs = [r["accession"] for r in read(listing) if r["accession"] in genomes]

    # query genes
    queries = set()
    for r in read(prefix + "_repeats.tsv"):
        if (role[r["accession"]] == "gene" and r["class"] in TARGET and int(r["length"]) >= 20
                and r["distance_main"] != "" and int(r["distance_main"]) <= 5000
                and r["coding"] == "coding" and r["gene"] != ""
                and ssr.has_site(ssr.decode_sites(r["sites"]), 0, 3)):
            queries.add((r["accession"], r["contig"], r["gene"]))
    copies = read(prefix + "_genes.tsv")
    queries -= {(g["accession"], g["contig"], g["gene"]) for g in copies}
    nuclease = {(g["accession"], g["contig"], g["gene"]) for g in copies if g["rule"] in ("strict", "main")}

    # protein files
    target = tmp / "all_proteins.faa"
    query = tmp / "query_proteins.faa"
    n_q = 0
    with open(target, "w", newline="\n") as ft, open(query, "w", newline="\n") as fq:
        for acc in accs:
            for name, seq in proteins_of(data_dir, acc):
                contig, gene = name.rsplit("|", 1)
                seq = seq.rstrip("*")
                ft.write(f">{acc}|{name}\n{seq}\n")
                if (acc, contig, gene) in queries:
                    fq.write(f">{acc}|{name}\n{seq}\n")
                    n_q += 1
    out = tmp / "hits.m8"
    subprocess.run([mmseqs, "easy-search", str(query), str(target), str(out), str(tmp / "search_tmp"),
                    "--min-seq-id", "0.3", "-c", "0.6", "--cov-mode", "2", "-e", "1e-5", "-s", "7.5",
                    "--max-seqs", "100000", "--threads", "6", "-v", "1",
                    "--format-output", "query,target,pident,qcov,evalue,bits"],
                   check=True, stdout=subprocess.DEVNULL)
    best = {}
    with open(out) as fh:
        for line in fh:
            q, t, pident, qcov, evalue, bits = line.rstrip("\n").split("\t")
            if t not in best or float(bits) > best[t][3]:
                best[t] = (q, float(pident), float(qcov), float(bits))

    # regions
    by_acc = defaultdict(list)
    for t in best:
        by_acc[t.split("|", 1)[0]].append(t)
    rows = []
    for acc in sorted(by_acc):
        genes = {}
        with gzip.open(Path(data_dir) / "work" / acc / "genes.tsv.gz", "rt", newline="") as fh:
            for g in csv.DictReader(fh, delimiter="\t"):
                genes[(g["contig"], g["gene"])] = (int(g["begin"]) - 1, int(g["end"]))
        reps = defaultdict(list)
        for r in read(Path(data_dir) / "work" / acc / "repeats.tsv"):
            if r["class"] in TARGET and int(r["length"]) >= 20:
                reps[r["contig"]].append((int(r["start"]), int(r["end"]),
                                          ssr.has_site(ssr.decode_sites(r["sites"]), 0, 3),
                                          ssr.has_site(ssr.decode_sites(r["sites_opp"]), 0, 3)))
        near = defaultdict(list)                     # nuclease copies, to tell near from far
        for g in nuclease:
            if g[0] == acc:
                near[g[1]].append(genes.get((g[1], g[2])))
        for t in sorted(by_acc[acc]):
            _, name = t.split("|", 1)
            contig, gene = name.rsplit("|", 1)
            b, e = genes[(contig, gene)]
            lo, hi = b - PAD, e + PAD
            inside = [x for x in reps[contig] if x[0] >= lo and x[1] <= hi]
            dist = min((max(0, b - ge, gb - e) for gb, ge in filter(None, near[contig])), default="")
            if (acc, contig, gene) in queries:
                place = "query gene itself (has the repeat and site by definition)"
            elif role[acc] == "gene":
                place = "gene genome, other gene within 10 kb of the nuclease gene" \
                    if dist != "" and dist <= 10000 else "gene genome, elsewhere"
            else:
                place = role[acc] + " genome"
            q, pident, qcov, bits = best[t]
            rows.append([acc, contig, gene, b, e, place, int((acc, contig, gene) in queries), q,
                         pident, qcov, bits, len(inside), sum(x[2] for x in inside),
                         sum(x[2] or x[3] for x in inside)])
    with open(prefix + "_homolog_regions.tsv", "w", newline="\n") as fh:
        fh.write("accession\tcontig\tgene\tbegin0\tend\tplace\tis_query\tbest_query\tidentity\t"
                 "query_cover\tbits\trepeats20\twith_site\twith_site_either_strand\n")
        for r in rows:
            if r[11] > 0 or r[6]:               # the table would be 7 MB with every region
                fh.write("\t".join(str(x) for x in r) + "\n")
    c = Counter()
    for r in rows:
        c[(r[5], "regions")] += 1
        c[(r[5], "with_repeat")] += r[11] > 0
        c[(r[5], "with_repeat_and_site")] += r[12] > 0
        c[(r[5], "with_repeat_and_site_either_strand")] += r[13] > 0
        c[(r[5], "genomes")] += 0
    places = sorted({r[5] for r in rows})
    with open(prefix + "_homolog_summary.tsv", "w", newline="\n") as fh:
        fh.write("place\tgenomes_with_a_homolog\thomolog_regions\twith_repeat\twith_repeat_and_site\t"
                 "with_repeat_and_site_either_strand\n")
        for p in places:
            n_g = len({r[0] for r in rows if r[5] == p})
            line = [p, n_g, c[(p, "regions")], c[(p, "with_repeat")], c[(p, "with_repeat_and_site")],
                    c[(p, "with_repeat_and_site_either_strand")]]
            fh.write("\t".join(str(x) for x in line) + "\n")
            print(*line, sep=" | ")
    print(f"{len(queries)} query genes ({n_q} written), {len(best)} homologs")


if __name__ == "__main__":
    main()
