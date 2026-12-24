"""The page's group tests: does a half-site abut a repeat near the gene in more
groups of similar proteins than after shuffling?

The page describes two tests. Its loci are not published, so both are applied
here to this re-run's own loci (every copy of the gene, "main" rule, with at
least 3 kb of sequence downstream). All copies are grouped, so that other
scripts can use the groups; only loci with 3 kb downstream are scored. Each
repeat is related to each locus on its contig separately, so two copies close
together each get the repeats downstream of them.

strict (the page: "specified in advance")
    proteins grouped at 40% identity with MMseqs2; repeats of 20+ letters,
    units of 2-12; the gene and 3 kb downstream, both strands (a half-site at
    either end of the repeat counts); gap 0-3; a group has a site when half or
    more of its loci have one; scored for the half-site alone and with GG
    (GG-N8-TTG[CA]); 200 shuffles.
exploratory
    groups at 85% identity; repeats of 15+ letters, units of 2-6; up to 8 kb
    downstream, the gene's strand only. The page does not say how many loci of
    a group must have the site; both "any" and "half or more" are given.

Shuffles: the 50 letters before each repeat (on the strand being read) are
shuffled, keeping letter pairs ("dinuc") or single letters ("mono"); the
repeat itself is kept.

Usage:
    python -I group_test.py PREFIX MMSEQS TMP_DIR N_SHUFFLES
Writes PREFIX_groups.tsv and PREFIX_group_loci.tsv.
"""
import csv
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ssr  # noqa: E402
from collect import relate  # noqa: E402

TARGET = ("AAG", "AAGC")
WIDTH = 50
READINGS = {
    # name: (identity, min_len, max_unit, reach, strands, share of loci needed)
    "strict": (0.40, 20, 12, 3000, "both", 0.5),
    "exploratory, any locus": (0.85, 15, 6, 8000, "gene", 0.0),
    "exploratory, half or more": (0.85, 15, 6, 8000, "gene", 0.5),
}


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def cluster(mmseqs, proteins, identity, tmp):
    """{locus: cluster representative} from MMseqs2 easy-cluster."""
    tmp = Path(tmp).resolve()
    tmp.mkdir(parents=True, exist_ok=True)
    if Path(mmseqs).exists():
        mmseqs = str(Path(mmseqs).resolve())
    tag = f"id{int(identity * 100)}"
    fasta = tmp / f"{tag}.faa"
    with open(fasta, "w", newline="\n") as fh:
        for i, (locus, seq) in enumerate(proteins):
            fh.write(f">p{i}\n{seq}\n")
    subprocess.run([mmseqs, "easy-cluster", str(fasta), str(tmp / tag), str(tmp / (tag + "_tmp")),
                    "--min-seq-id", str(identity), "-v", "1"], check=True,
                   stdout=subprocess.DEVNULL)
    out = {}
    with open(tmp / f"{tag}_cluster.tsv") as fh:
        for line in fh:
            rep, member = line.split()
            out[proteins[int(member[1:])][0]] = proteins[int(rep[1:])][0]
    return out


def score(rep, strands, gene_strand, flanks=None, need_gg=False):
    """Does this repeat have a half-site (gap 0-3) in the reading asked for?
    `flanks` replaces the two 5' flanks (shuffled controls)."""
    f = flanks or (rep["flank5"], rep["flank5_opp"])
    first_strand = "-" if rep["orientation"] == "-" else "+"
    use = []
    if strands == "both" or first_strand == gene_strand:
        use.append((f[0], rep["run_head"]))
    if strands == "both" or first_strand != gene_strand:
        use.append((f[1], rep["run_head_opp"]))
    for flank, head in use:
        flank = "" if flank == "." else flank
        if ssr.has_site(ssr.half_sites(flank, head, 0, 3), 0, 3, need_gg):
            return True
    return False


def shuffled(rep, kind, rng):
    fn = ssr.shuffle_dinuc if kind == "dinuc" else ssr.shuffle_mono
    out = []
    for f in (rep["flank5"], rep["flank5_opp"]):
        f = "" if f == "." else f
        part = f[-WIDTH:]
        out.append(f if (len(part) < 8 or "N" in part) else f[:-WIDTH] + fn(part, rng))
    return out


def main():
    prefix, mmseqs, tmp, n_shuffles = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    every = {(g["accession"], g["contig"], g["gene"]): g for g in read(prefix + "_genes.tsv")
             if g["rule"] in ("strict", "main")}
    loci = {k: g for k, g in every.items() if int(g["room_downstream"]) >= 3000}
    on_contig = defaultdict(list)
    for r in read(prefix + "_repeats.tsv"):
        on_contig[(r["accession"], r["contig"])].append(r)
    reps_of = defaultdict(list)
    for k, g in loci.items():
        gene = dict(begin=int(g["begin"]), end=int(g["end"]), strand=g["strand"])
        for r in on_contig[k[:2]]:
            dist, side, _ = relate(int(r["start"]), int(r["end"]), r["orientation"], gene)
            if side in ("inside", "downstream") and dist <= 10000:
                reps_of[k].append(dict(r, _len=int(r["length"]), _dist=dist, _period=int(r["period"])))
    proteins = sorted((k, g["sequence"]) for k, g in every.items())
    clusters = {idn: cluster(mmseqs, proteins, idn, tmp) for idn in (0.40, 0.85)}

    summary, per_locus = [], {k: {} for k in loci}
    for name, (idn, min_len, max_unit, reach, strands, share) in READINGS.items():
        groups = defaultdict(list)
        for k in loci:
            groups[clusters[idn][k]].append(k)
        sel = {k: [r for r in reps_of[k] if r["_len"] >= min_len and r["_period"] <= max_unit
                   and r["_dist"] <= reach] for k in loci}

        def groups_with(has):
            n = 0
            for members in groups.values():
                hits = sum(1 for k in members if has[k])
                if hits and hits >= share * len(members):
                    n += 1
            return n

        for label, need_gg, keep in (("half-site", False, None), ("half-site with GG", True, None),
                                     ("half-site, not at AAG or AAGC repeats", False, "other")):
            def usable(r):
                return keep is None or r["class"] not in TARGET
            obs = {k: any(score(r, strands, loci[k]["strand"], need_gg=need_gg)
                          for r in sel[k] if usable(r)) for k in loci}
            if label == "half-site":
                for k in loci:
                    per_locus[k][name] = int(obs[k])
            row = [name, label, len(loci), sum(obs.values()), len(groups), groups_with(obs)]
            for kind in ("dinuc", "mono"):
                counts, locus_counts = [], []
                for i in range(n_shuffles):
                    has = {}
                    for k in loci:
                        hit = False
                        for r in sel[k]:
                            if not usable(r):
                                continue
                            rng = ssr.make_rng("group", name, kind, i, *k, r["start"])
                            if score(r, strands, loci[k]["strand"], shuffled(r, kind, rng), need_gg):
                                hit = True
                                break
                        has[k] = hit
                    counts.append(groups_with(has))
                    locus_counts.append(sum(has.values()))
                counts.sort()
                row += [round(sum(counts) / n_shuffles, 2), counts[0], counts[-1],
                        round(sum(locus_counts) / n_shuffles, 2)]
            summary.append(row)
    with open(prefix + "_groups.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(["reading", "scored", "loci", "loci_with_site", "groups", "groups_with_site",
                            "dinuc_shuffle_mean_groups", "dinuc_min", "dinuc_max", "dinuc_mean_loci",
                            "mono_shuffle_mean_groups", "mono_min", "mono_max", "mono_mean_loci"]) + "\n")
        for row in summary:
            fh.write("\t".join(str(x) for x in row) + "\n")
    with open(prefix + "_group_loci.tsv", "w", newline="\n") as fh:
        names = list(READINGS)
        fh.write("\t".join(["accession", "contig", "gene", "group_40", "group_85", "scored",
                            "repeats_in_reach"] + ["site: " + n for n in names]) + "\n")
        for k in sorted(every):
            fh.write("\t".join(list(k) + ["|".join(clusters[0.40][k]), "|".join(clusters[0.85][k]),
                                          str(int(k in loci)), str(len(reps_of[k])) if k in loci else ""] +
                               [str(per_locus[k][n]) if k in loci else "" for n in names]) + "\n")
    for row in summary:
        print(row[0], "|", row[1], "| loci", row[2], "with site", row[3], "| groups", row[4],
              "with site", row[5], "| shuffled (pairs kept)", row[6])


if __name__ == "__main__":
    main()
