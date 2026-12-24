"""Is the half-site explained by the protein the repeat lies in?

Three tests from the page, on AAG/AAGC repeats of 20+ letters within NEAR
letters of the gene (the page: 3 kb), in genomes with the gene ("main" rule):

1. Codon shuffle. For a repeat inside a predicted gene, the codons of that
   gene are permuted among positions that encode the same amino acid (the
   protein and the gene's codon counts stay the same; codons that overlap the
   repeat stay in place) N times, and the half-site is scored again.
2. TT-ending codon. Where the repeat is read as a run of GAA codons preceded
   by an alanine codon, the codon before the alanine is examined: does it end
   in TT? Compared with all other codons for the same amino acid in that gene.
3. Repeats outside genes. Share with a half-site, against shuffles of the 50
   letters before the repeat that keep its letter pairs.

Usage:
    python -I codon_tests.py PREFIX DATA_DIR N [NEAR]
Writes PREFIX_codon_repeats.tsv (one row per repeat) and PREFIX_codon.tsv.
Groups are the 40%-identity protein groups of group_test.py when
PREFIX_group_loci.tsv exists; a locus missing from it is its own group.
"""
import csv
import gzip
import os
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ssr  # noqa: E402
from scan_genomes import read_fasta  # noqa: E402

TARGET = ("AAG", "AAGC")
WIDTH = 50


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def gene_table(path):
    genes = {}
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            genes[(r["contig"], r["gene"])] = (int(r["begin"]), int(r["end"]), r["strand"],
                                               r["partial_begin"] + r["partial_end"])
    return genes


def site_after_permutation(contig, start, end, orientation, begin, gene_end, strand, n, rng):
    """Half-site (gap 0-3) rate over n synonymous permutations of the gene
    spanning [begin-1, gene_end) around the repeat [start, end)."""
    g0, g1 = begin - 1, gene_end
    w0, w1 = max(0, min(g0, start - 70)), min(len(contig), max(g1, end + 70))
    cds = contig[g0:g1] if strand == "+" else ssr.revcomp(contig[g0:g1])
    if strand == "+":
        cs, ce = start - g0, end - g0
    else:
        cs, ce = g1 - end, g1 - start
    keep = set(range(cs // 3, (ce - 1) // 3 + 1))
    keep.add(len(cds) // 3 - 1)                       # the stop codon
    hits = 0
    for _ in range(n):
        new = ssr.shuffle_synonymous(cds, keep, rng)
        if strand == "-":
            new = ssr.revcomp(new)
        window = contig[w0:g0] + new + contig[g1:w1]
        flank5, run = ssr.oriented(window, start - w0, end - w0, orientation)
        hits += ssr.has_site(ssr.half_sites(flank5, run, 0, 3), 0, 3)
    return hits / n


def tt_codon(contig, start, end, begin, gene_end, strand):
    """For a sense-strand AAG run: find the first full GAA codon of the run.
    Returns None unless the codon before it is alanine; otherwise
    (codon before the alanine, its amino acid, TT-ending codons for that amino
    acid elsewhere in the gene, all codons for it elsewhere)."""
    g0, g1 = begin - 1, gene_end
    cds = contig[g0:g1] if strand == "+" else ssr.revcomp(contig[g0:g1])
    cs = start - g0 if strand == "+" else g1 - end
    ce = cs + (end - start)
    first = (cs + 2) // 3                               # first codon lying fully in the run
    while first * 3 + 3 <= ce and cds[first * 3:first * 3 + 3] != "GAA":
        first += 1
    if first * 3 + 3 > ce or first < 2:
        return None
    codons = [cds[i:i + 3] for i in range(0, len(cds) - len(cds) % 3, 3)]
    if ssr.CODON_TABLE.get(codons[first - 1]) != "A":
        return None
    before = codons[first - 2]
    aa = ssr.CODON_TABLE.get(before)
    if aa is None:
        return None
    same = [c for i, c in enumerate(codons) if i != first - 2 and ssr.CODON_TABLE.get(c) == aa]
    return before, aa, sum(c.endswith("TT") for c in same), len(same)


def mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def main():
    prefix, data_dir, n = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3])
    near = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
    group = {}
    if os.path.exists(prefix + "_group_loci.tsv"):
        for r in read(prefix + "_group_loci.tsv"):
            group[(r["accession"], r["contig"], r["gene"])] = r["group_40"]
    wanted = defaultdict(list)
    for r in read(prefix + "_repeats.tsv"):
        if r["class"] in TARGET and int(r["length"]) >= 20 and r["distance_main"] != "" \
                and int(r["distance_main"]) <= near:
            wanted[r["accession"]].append(r)
    out_rows = []
    for acc in sorted(wanted):
        files = sorted((data_dir / "genomes" / acc).glob("*_genomic.fna.gz"))
        contigs = dict(read_fasta(files[0]))
        genes = gene_table(data_dir / "work" / acc / "genes.tsv.gz")
        for r in wanted[acc]:
            start, end = int(r["start"]), int(r["end"])
            locus = (acc, r["contig"], r["near_gene"])
            grp = group.get(locus, "|".join(locus))
            site = int(ssr.has_site(ssr.decode_sites(r["sites"]), 0, 3))
            row = dict(accession=acc, contig=r["contig"], start=start, length=r["length"],
                       unit_class=r["class"], coding=r["coding"], sense=r["sense"], group=grp,
                       site=site, permuted_rate="", shuffled_rate="", codon_before_ala="",
                       amino_acid="", same_aa_tt="", same_aa_all="")
            rng = ssr.make_rng("codon", acc, r["contig"], start)
            if r["coding"] == "coding":
                begin, gene_end, strand, partial = genes[(r["contig"], r["gene"])]
                if partial != "00" or (gene_end - begin + 1) % 3:
                    row["coding"] = "coding, gene incomplete"
                else:
                    row["permuted_rate"] = round(site_after_permutation(
                        contigs[r["contig"]], start, end, r["orientation"], begin, gene_end, strand, n, rng), 4)
                    if r["sense"] == "1" and r["class"] == "AAG":
                        tt = tt_codon(contigs[r["contig"]], start, end, begin, gene_end, strand)
                        if tt:
                            row.update(codon_before_ala=tt[0], amino_acid=tt[1],
                                       same_aa_tt=tt[2], same_aa_all=tt[3])
            elif r["coding"] == "noncoding":
                f = "" if r["flank5"] == "." else r["flank5"]
                rate = ssr.shuffled_site_rate(f, r["run_head"], n, rng, 0, 3, "dinuc", WIDTH)
                row["shuffled_rate"] = "" if rate is None else round(rate, 4)
            out_rows.append(row)
    cols = list(out_rows[0]) if out_rows else []
    with open(prefix + "_codon_repeats.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in out_rows:
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")

    summary = []

    def paired(rows, key, label):
        rows = [r for r in rows if r[key] != ""]
        by_group = defaultdict(list)
        for r in rows:
            by_group[r["group"]].append(r)
        obs = [mean([r["site"] for r in g]) for g in by_group.values()]
        alt = [mean([float(r[key]) for r in g]) for g in by_group.values()]
        p = ""
        diffs = [a - b for a, b in zip(obs, alt) if a != b]
        if len(diffs) >= 6:
            from scipy.stats import wilcoxon
            p = "%.2g" % wilcoxon(obs, alt).pvalue
        summary.append([label, len(rows), sum(r["site"] for r in rows),
                        round(mean([r["site"] for r in rows]), 3),
                        round(mean([float(r[key]) for r in rows]), 3),
                        len(by_group), round(mean(obs), 3), round(mean(alt), 3), p])

    coding = [r for r in out_rows if r["coding"] == "coding"]
    paired(coding, "permuted_rate", "inside a gene: observed vs codons permuted")
    paired([r for r in coding if r["sense"] == "1"], "permuted_rate",
           "inside a gene, same strand: observed vs codons permuted")
    paired([r for r in coding if r["unit_class"] == "AAG"], "permuted_rate",
           "inside a gene, AAG only: observed vs codons permuted")
    paired([r for r in out_rows if r["coding"] == "noncoding"], "shuffled_rate",
           "outside genes: observed vs flank shuffled")
    paired([r for r in out_rows if r["coding"] == "noncoding" and r["unit_class"] == "AAGC"],
           "shuffled_rate", "outside genes, AAGC only: observed vs flank shuffled")
    with open(prefix + "_codon.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(["test", "repeats", "with_site", "share_observed", "share_randomized",
                            "groups", "group_mean_observed", "group_mean_randomized", "wilcoxon_p"]) + "\n")
        for row in summary:
            fh.write("\t".join(str(x) for x in row) + "\n")
        tt = [r for r in out_rows if r["codon_before_ala"]]
        n_tt = sum(r["codon_before_ala"].endswith("TT") for r in tt)
        same_tt, same_all = sum(r["same_aa_tt"] for r in tt), sum(r["same_aa_all"] for r in tt)
        sense_aag = [r for r in coding if r["sense"] == "1" and r["unit_class"] == "AAG"]
        fh.write(f"same-strand AAG repeats inside a complete gene\t{len(sense_aag)}\t\t\t\t\t\t\t\n")
        fh.write(f"of them: GAA run preceded by an alanine codon\t{len(tt)}\t\t\t\t\t\t\t\n")
        # expected share: pooled over all same-amino-acid codons (as the page
        # words it), and as the mean of the per-repeat shares (like for like
        # with the observed share); then both again as means over groups
        usable = [r for r in tt if r["same_aa_all"]]
        per_repeat = [r["same_aa_tt"] / r["same_aa_all"] for r in usable]
        by_group = defaultdict(list)
        for r in usable:
            by_group[r["group"]].append((int(r["codon_before_ala"].endswith("TT")),
                                         r["same_aa_tt"] / r["same_aa_all"]))
        g_obs = [mean([x[0] for x in g]) for g in by_group.values()]
        g_exp = [mean([x[1] for x in g]) for g in by_group.values()]
        fh.write(f"codon before the alanine ends in TT (randomized: pooled other codons)\t{len(tt)}\t{n_tt}\t"
                 f"{round(n_tt / len(tt), 3) if tt else ''}\t"
                 f"{round(same_tt / same_all, 3) if same_all else ''}\t\t\t\t\n")
        fh.write(f"codon before the alanine ends in TT (randomized: mean of per-repeat shares)\t"
                 f"{len(usable)}\t{sum(r['codon_before_ala'].endswith('TT') for r in usable)}\t"
                 f"{round(mean([float(r['codon_before_ala'].endswith('TT')) for r in usable]), 3) if usable else ''}\t"
                 f"{round(mean(per_repeat), 3) if usable else ''}\t{len(by_group)}\t"
                 f"{round(mean(g_obs), 3) if usable else ''}\t{round(mean(g_exp), 3) if usable else ''}\t\n")
    for line in open(prefix + "_codon.tsv").read().splitlines():
        print(line)


if __name__ == "__main__":
    main()
