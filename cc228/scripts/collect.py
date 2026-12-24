"""Join genes, repeats and the nuclease gene into three tables.

Usage:
    python -I collect.py LIST.tsv DATA_DIR OUT_PREFIX

Writes
    OUT_PREFIX_genes.tsv    one row per protein passing the "loose" rule
    OUT_PREFIX_repeats.tsv  every AAG/AAGC repeat (15 letters or more) of every
                            genome, and every other repeat within 10 kb of a
                            gene copy; with the distance to the nearest copy
                            under each rule, and the side relative to the
                            nearest copy passing the "main" rule
    OUT_PREFIX_genomes.tsv  one row per genome: copies per rule, repeat counts,
                            and half-site counts for all other repeat classes
                            (the background rate)

Distance is the number of letters between the repeat and the gene (0 when they
overlap); "side" is read along the gene's own strand.
"""
import csv
import gzip
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genedef  # noqa: E402
import ssr  # noqa: E402

TARGET = ("AAG", "AAGC")
NEAR_KEEP = 10000


def read_genes(path):
    genes = {}
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            genes[(r["contig"], r["gene"])] = r
    return genes


def relate(rep_start, rep_end, orientation, gene):
    """(distance, side, same_strand) of a repeat relative to one gene copy."""
    g0, g1, strand = gene["begin"] - 1, gene["end"], gene["strand"]
    if rep_end <= g0:
        dist, left = g0 - rep_end, True
    elif rep_start >= g1:
        dist, left = rep_start - g1, False
    else:
        return 0, "inside", int(orientation in (strand, "b"))
    side = "upstream" if left == (strand == "+") else "downstream"
    return dist, side, int(orientation in (strand, "b"))


def main():
    listing, data_dir, prefix = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
    with open(listing, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    gene_cols = ["accession", "contig", "gene", "begin", "end", "strand", "aa", "partial",
                 "contig_len", "room_upstream", "room_downstream", "rule",
                 "cc228_dbd_score", "cc228_nuc_score", "Sigma54_DBD_score", "Sigma54_AID_score",
                 "Sigma54_CBD_score", "GIY-YIG_score", "cc228_nuc_from", "cc228_nuc_to", "sequence"]
    rep_cols = ["accession", "contig", "contig_len", "start", "end", "length", "period", "unit",
                "class", "orientation", "sites", "coding", "gene", "gene_strand", "sense", "frame",
                "near_gene", "distance_main", "side", "same_strand", "distance_strict", "distance_loose",
                "flank5", "run_head",
                "sites_opp", "flank5_opp", "run_head_opp"]
    genome_cols = ["accession", "set", "family", "n_contigs_with_repeats", "genome_repeats",
                   "copies_strict", "copies_main", "copies_loose",
                   "target15", "target20", "target20_site03", "target20_near5k", "target20_near5k_site03",
                   "other20", "other20_site03", "other20_site_m2_3"]
    with open(prefix + "_genes.tsv", "w", newline="\n") as fg, \
            open(prefix + "_repeats.tsv", "w", newline="\n") as fr, \
            open(prefix + "_genomes.tsv", "w", newline="\n") as fo:
        fg.write("\t".join(gene_cols) + "\n")
        fr.write("\t".join(rep_cols) + "\n")
        fo.write("\t".join(genome_cols) + "\n")
        for row in rows:
            acc = row["accession"]
            work = data_dir / "work" / acc
            genes = read_genes(work / "genes.tsv.gz")
            with open(work / "contigs.tsv", newline="") as fh:
                contig_len = {r["contig"]: int(r["length"]) for r in csv.DictReader(fh, delimiter="\t")}
            with open(work / "repeats.tsv", newline="") as fh:
                reps = list(csv.DictReader(fh, delimiter="\t"))
            copies = []
            with open(work / "gene_hits.tsv", newline="") as fh:
                for h in csv.DictReader(fh, delimiter="\t"):
                    rule = genedef.best_rule(h)
                    if not rule:
                        continue
                    g = genes[(h["contig"], h["gene"])]
                    begin, end = int(g["begin"]), int(g["end"])
                    clen = contig_len[h["contig"]]
                    copy = dict(h, accession=acc, begin=begin, end=end, strand=g["strand"],
                                partial=g["partial_begin"] + g["partial_end"], rule=rule,
                                contig_len=clen)
                    up, down = begin - 1, clen - end
                    if g["strand"] == "-":
                        up, down = down, up
                    copy["room_upstream"], copy["room_downstream"] = up, down
                    copies.append(copy)
                    fg.write("\t".join(str(copy.get(c, "")) for c in gene_cols) + "\n")
            count = dict.fromkeys(genome_cols[5:], 0)
            for rule in genedef.RULES:
                count["copies_" + rule] = sum(("strict", "main", "loose").index(c["rule"]) <=
                                              ("strict", "main", "loose").index(rule) for c in copies)
            order = ("strict", "main", "loose")
            passing = {rule: [c for c in copies if order.index(c["rule"]) <= order.index(rule)]
                       for rule in genedef.RULES}
            for r in reps:
                start, end, length = int(r["start"]), int(r["end"]), int(r["length"])
                sites = ssr.decode_sites(r["sites"])
                site03 = ssr.has_site(sites, 0, 3)
                target = r["class"] in TARGET
                out = dict(r, accession=acc)
                nearest = {}
                for rule in genedef.RULES:
                    best = None
                    for c in passing[rule]:
                        if c["contig"] != r["contig"]:
                            continue
                        d, side, same = relate(start, end, r["orientation"], c)
                        if best is None or d < best[0]:
                            best = (d, side, same, c["gene"])
                    nearest[rule] = best
                    if best is not None:
                        out["distance_" + rule] = best[0]
                if nearest["main"] is not None:
                    out.update(side=nearest["main"][1], same_strand=nearest["main"][2],
                               near_gene=nearest["main"][3])
                near5 = nearest["main"] is not None and nearest["main"][0] <= 5000
                if target:
                    count["target15"] += 1
                    if length >= 20:
                        count["target20"] += 1
                        count["target20_site03"] += site03
                        count["target20_near5k"] += near5
                        count["target20_near5k_site03"] += near5 and site03
                elif length >= 20:
                    count["other20"] += 1
                    count["other20_site03"] += site03
                    count["other20_site_m2_3"] += ssr.has_site(sites, -2, 3)
                if target or (nearest["loose"] is not None and nearest["loose"][0] <= NEAR_KEEP):
                    fr.write("\t".join(str(out.get(c, "")) for c in rep_cols) + "\n")
            family = row.get("gtdb_taxonomy", "").split(";")[4] if row.get("gtdb_taxonomy") else ""
            fo.write("\t".join(str(x) for x in [acc, row.get("set", ""), family, len({r["contig"] for r in reps}),
                                                 len(reps)] + [count[c] for c in genome_cols[5:]]) + "\n")
    print("wrote", prefix + "_genes.tsv, _repeats.tsv, _genomes.tsv")


if __name__ == "__main__":
    main()
