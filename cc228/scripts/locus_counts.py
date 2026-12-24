"""Per gene copy (locus): is there an AAG/AAGC repeat of 20+ letters within
5 kb, and does it have a half-site?

The page counts loci "with complete flanks"; here a locus has complete flanks
when its contig continues for at least 5 kb on both sides of the gene.

Usage:
    python -I locus_counts.py LIST.tsv PREFIX
Writes PREFIX_loci.tsv (one row per copy passing the main rule),
PREFIX_loci_summary.tsv, and PREFIX_away.tsv: AAG/AAGC repeats (20+) by where
they lie relative to a copy of the gene or to a partial match (a protein
passing only the loose rule), and the partial matches by kind.
"""
import csv
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ssr  # noqa: E402
from collect import relate  # noqa: E402

TARGET = ("AAG", "AAGC")
NEAR = 5000


def read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    listing, prefix = sys.argv[1], sys.argv[2]
    taxonomy = {r["accession"]: r.get("gtdb_taxonomy", "") for r in read(listing)}
    reps = defaultdict(list)
    for r in read(prefix + "_repeats.tsv"):
        if r["class"] in TARGET and int(r["length"]) >= 20:
            reps[(r["accession"], r["contig"])].append(r)
    rows, count = [], Counter()
    for g in read(prefix + "_genes.tsv"):
        if g["rule"] == "loose":
            continue
        gene = dict(begin=int(g["begin"]), end=int(g["end"]), strand=g["strand"])
        near = [r for r in reps[(g["accession"], g["contig"])]
                if relate(int(r["start"]), int(r["end"]), r["orientation"], gene)[0] <= NEAR]
        site = [r for r in near if ssr.has_site(ssr.decode_sites(r["sites"]), 0, 3)]
        complete = int(int(g["room_upstream"]) >= NEAR and int(g["room_downstream"]) >= NEAR)
        tax = taxonomy.get(g["accession"], "").split(";")
        phylum = tax[1] if len(tax) > 1 else ""
        rows.append([g["accession"], g["contig"], g["gene"], g["rule"], phylum, complete,
                     len(near), len(site)])
        for group in ("all loci", "rule " + g["rule"],
                      "Campylobacterota" if phylum == "p__Campylobacterota" else "other phyla"):
            for flank in ("any flanks",) + (("complete flanks",) if complete else ()):
                count[(group, flank, "loci")] += 1
                count[(group, flank, "with repeat")] += bool(near)
                count[(group, flank, "with repeat and site")] += bool(site)
    with open(prefix + "_loci.tsv", "w", newline="\n") as fh:
        fh.write("accession\tcontig\tgene\trule\tphylum\tcomplete_flanks\trepeats_within_5kb\twith_site\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    with open(prefix + "_loci_summary.tsv", "w", newline="\n") as fh:
        fh.write("loci\tflanks\tcount\twith_repeat_within_5kb\twith_repeat_and_site\n")
        for group in ("all loci", "rule strict", "rule main", "other phyla", "Campylobacterota"):
            for flank in ("complete flanks", "any flanks"):
                line = [group, flank, count[(group, flank, "loci")], count[(group, flank, "with repeat")],
                        count[(group, flank, "with repeat and site")]]
                fh.write("\t".join(str(x) for x in line) + "\n")
                print(*line, sep=" | ")

    # repeats by where they lie, and partial matches by kind
    copies = read(prefix + "_genes.tsv")
    best = defaultdict(set)
    for g in copies:
        best[g["accession"]].add("main" if g["rule"] in ("strict", "main") else "loose")

    def kind_of(g):
        nuc = float(g["cc228_nuc_score"] or 0)
        dbd = float(g["cc228_dbd_score"] or 0)
        if nuc >= 15 and dbd >= 10:
            return "both parts, weak or short"
        return "nuclease part only" if nuc >= 50 else "DNA-binding part only"

    where = Counter()
    site_near_partial = set()
    for (acc, contig), rs in reps.items():
        for r in rs:
            site = ssr.has_site(ssr.decode_sites(r["sites"]), 0, 3)
            if "main" in best[acc]:
                if r["distance_main"] == "":
                    k = "genome with the gene: on a contig without a copy"
                elif int(r["distance_main"]) <= NEAR:
                    k = "genome with the gene: within 5 kb of a copy"
                else:
                    k = "genome with the gene: same contig, more than 5 kb away"
            elif "loose" in best[acc]:
                if r["distance_loose"] == "":
                    k = "genome with a partial match only: on a contig without one"
                elif int(r["distance_loose"]) <= NEAR:
                    k = "genome with a partial match only: within 5 kb of it"
                    if site:
                        site_near_partial.add((acc, contig))
                else:
                    k = "genome with a partial match only: same contig, more than 5 kb away"
            else:
                k = "genome without the gene"
            where[(k, "n")] += 1
            where[(k, "site")] += site
    partial = Counter()
    for g in copies:
        if g["rule"] == "loose" and "main" not in best[g["accession"]]:
            # near = an AAG/AAGC repeat with a half-site within 5 kb of this protein
            gene = dict(begin=int(g["begin"]), end=int(g["end"]), strand=g["strand"])
            near = any(relate(int(r["start"]), int(r["end"]), r["orientation"], gene)[0] <= NEAR
                       and ssr.has_site(ssr.decode_sites(r["sites"]), 0, 3)
                       for r in reps[(g["accession"], g["contig"])])
            partial[(kind_of(g), "n")] += 1
            partial[(kind_of(g), "near")] += near
    with open(prefix + "_away.tsv", "w", newline="\n") as fh:
        fh.write("table\twhat\tcount\twith_half_site_or_with_such_a_repeat_within_5kb\n")
        for k in sorted({k for k, _ in where}):
            fh.write(f"repeats by place\t{k}\t{where[(k, 'n')]}\t{where[(k, 'site')]}\n")
            print(k, where[(k, "site")], "of", where[(k, "n")])
        for k in sorted({k for k, _ in partial}):
            fh.write(f"partial matches by kind\t{k}\t{partial[(k, 'n')]}\t{partial[(k, 'near')]}\n")
            print("partial match,", k, partial[(k, "near")], "of", partial[(k, "n")])


if __name__ == "__main__":
    main()
