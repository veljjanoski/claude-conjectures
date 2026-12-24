"""Check the README's numbers against the result tables.

Recomputes each number from the tables in results/ with its own code (from
the per-genome, per-locus and per-read-count rows, not from the summary
tables where a row-level table exists), formats it as the README does, and
reports any that the README does not contain.

Usage, from the cc143 folder:
    python -I scripts/check_readme.py
"""
import csv
import re
import statistics
import sys
from collections import Counter

R = "results/"


def T(name):
    with open(R + name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


with open("README.md", encoding="utf-8") as fh:
    readme = re.sub(r"\s+", " ", fh.read().replace("−", "-"))
checks = []


def need(text, why):
    checks.append((text, why, text in readme))


def c(n):
    return f"{n:,}"


def pct(a, b, d=0):
    return f"{100 * a / b:.{d}f}%"


PERM = ("permuted", "both")


def count(rows, reading):
    found = [r for r in rows if r[reading] != "not_detected"]
    return sum(r[reading] in PERM for r in found), len(found)


def of(rows, reading):
    a, b = count(rows, reading)
    return f"{c(a)} of {c(b)}"


# ------------------------------------------------------------ genome search
G = {p: T(f"calls/{p}.genomes.tsv") for p in ("asgard", "asgard_ord", "rfam")}
g = G["asgard"]
asg = [r for r in g if r["group"] == "asgard"]
oth = [r for r in g if r["group"] == "other"]
named = [r for r in g if r["group"] == "named"]
assert all(r["status"] == "ok" for p in G for r in G[p])
need(f"({c(len(asg))} genomes)", "Asgard genomes")
need(f"({c(len(oth))} genomes in {len({r['phylum'] for r in oth})} phyla", "other genomes, phyla")
a, b = count(asg, "main")
need(f"| Asgard genomes with a 5S gene found | 347 of 400 | {b} of {len(asg)} |", "Asgard found")
need(f"| of them with a permuted gene | 235 (68%) | {a} ({pct(a, b)}) |", "Asgard permuted")
a2, b2 = count(oth, "main")
need(f"| Other archaea with a 5S gene found | 3,198 of 3,856 | {c(b2)} of {c(len(oth))} |", "others found")
need(f"| of them with a permuted gene | 0 | {a2} |", "others permuted")
need(f"{of(asg, 'whole_genes')} Asgard genomes and {of(oth, 'whole_genes')} others", "whole genes")
need(f"it is {of(asg, 'no_contig_ends')} and {of(oth, 'no_contig_ends')}", "no contig ends")
need(f"{len(asg) + len(oth) + len(named):,} genomes", "all genomes searched")

loci = T("calls/asgard.loci.tsv")
by_acc = {r["accession"]: r for r in g}
odd = [x for x in loci if x["call"] == "permuted" and by_acc[x["accession"]]["group"] == "other"]
assert len(odd) == 1
x = odd[0]
need(x["accession"], "the one other genome")
need(f"starts {x['room_before']} letter from the end of a contig, at profile position {x['first']}",
     "its place")
need(f"only {int(x['last']) - 120} positions past the middle", "its extent")

# the rule as written
aw = [r for r in oth if r["as_written"] in PERM]
need(f"calls {len(aw)} of the {c(count(oth, 'as_written')[1])} other genomes permuted", "as written")
aw_tandem = [r for r in aw if any(x["call"] == "tandem" for x in loci if x["accession"] == r["accession"])]
need(f"({len(aw_tandem)} of them through two genes in a row", "as written, tandem")
others_x = [y for y in loci if y["accession"] == x["accession"] and y is not x]
assert len(others_x) == 1 and "edge" in others_x[0]["flags"] and abs(int(others_x[0]["first"]) - int(x["first"])) <= 2
need(f"({count(asg, 'no_joining')[0]} without joining of split hits, {count(asg, 'main')[0]} with it)",
     "joining")

rows = [("Main (25 bits, 40 and 8 positions, guard, split hits joined)", "main"),
        ("Rule as written (no guard, no joining)", "as_written"),
        ("Guard, but split hits not joined", "no_joining"),
        ("Split hits joined only from pieces that pass E ≤ 0.05", "strong_pieces"),
        ("20 bits instead of 25", "bits20"), ("30 bits", "bits30"), ("40 bits", "bits40"),
        ("30 positions before the middle instead of 40", "a30"), ("50 positions", "a50"),
        ("4 of the first 19 positions instead of 8", "b4"), ("12 of the first 19", "b12"),
        ("E ≤ 0.001 instead of 0.05", "e_1e-3"), ("E ≤ 1", "e_1"),
        ("Whole genes only (100 of 120 positions)", "whole_genes"),
        ("No genes at a contig end", "no_contig_ends"),
        ("Any break position (8 positions on each side of the middle)", "any_position")]
for label, rd in rows:
    need(f"| {label} | {of(asg, rd)} | {of(oth, rd)} |", "reading " + rd)
need(f"and {count(oth, 'any_position')[0]} other genomes are called", "any position")

# lineages
for cls in sorted({r["class"] for r in asg}):
    rs = [r for r in asg if r["class"] == cls]
    a, b = count(rs, "main")
    need(f"| {cls} | {len(rs)} | {b} | {a} |", "class " + cls)
rs = [r for r in asg if r["family"] == "Promethearchaeaceae"]
a, b = count(rs, "main")
need(f"| of which family Promethearchaeaceae | {len(rs)} | {b} | {a} |", "Promethearchaeaceae")
H = [r for r in asg if r["class"] == "Heimdallarchaeia"]
need(f"it is {of(H, 'main')}, not all", "Heimdall main")
need(f"it is {of(H, 'whole_genes')}.", "Heimdall whole genes")
frag = sorted(int(x["covered"]) for x in loci
              if by_acc[x["accession"]] in H and by_acc[x["accession"]]["main"] == "ordinary")
need(f"({frag[0]} and {frag[1]} of the 120 positions", "Heimdall fragments")
assert len(frag) == 2
none = [r for r in asg if r["class"] in ("Thorarchaeia", "Hermodarchaeia", "Sifarchaeia")
        or r["family"] == "Promethearchaeaceae"]
a, b = count(none, "main")
assert a == 0
need(f"in {b} genomes with a 5S gene", "four groups")
with open("data/_listing/named_genomes.tsv", newline="") as fh:
    role = {r["accession"]: r["role"] for r in csv.DictReader(fh, delimiter="\t")}
page = [by_acc[a] for a in role if role[a] == "page_locus" or a == "GCA_001940665.2"]
assert len(page) == 14 and all(r["main"] in PERM for r in page)
need("All 14 carrier genomes the page lists", "page loci")
assert by_acc["GCA_002728275.1"]["main"] in PERM
assert all(by_acc[a]["main"] in PERM for a in role if role[a] == "culture_strain")

# assemblies
comp = [r for r in asg if r["ncbi_assembly_level"] == "Complete Genome"
        and r["main"] != "not_detected" and r["accession"] != "GCA_001940665.2"]
ncomp = sum(r["main"] in PERM for r in comp)
need(f"So do {ncomp} of the {len(comp)} other Asgard genomes that GTDB lists as complete", "complete")
assert all(r["family"] == "Promethearchaeaceae" for r in comp if r["main"] not in PERM)
carriers = [r for r in asg if r["main"] in PERM]
perm_loci = [x for x in loci if x["call"] == "permuted" and by_acc[x["accession"]]["group"] == "asgard"]
clean = {x["accession"] for x in perm_loci if "edge" not in x["flags"]}
need(f"In {len(clean)} of the {len(carriers)} carrier genomes", "away from contig ends")
need(f"In {len(carriers) - len(clean)} the only permuted gene", "only at a contig end")
dist = statistics.median(min(int(x["room_before"]), int(x["room_after"])) for x in perm_loci)
need(f"Over all {len(perm_loci)} permuted genes the median distance to the nearer contig end is "
     f"{c(int(dist))} letters", "median distance to contig end")
med = lambda rs, k: statistics.median(float(r[k]) for r in rs if r[k])
plain = [r for r in asg if r["main"] == "ordinary"]
need(f"median completeness {med(carriers, 'checkm2_completeness'):.1f}% and contamination "
     f"{med(carriers, 'checkm2_contamination'):.1f}%", "carrier quality")
need(f"against {med(plain, 'checkm2_completeness'):.1f}% and "
     f"{med(plain, 'checkm2_contamination'):.1f}%", "ordinary-only quality")
hq = [r for r in asg if r["main"] != "not_detected" and float(r["checkm2_completeness"]) >= 90
      and float(r["checkm2_contamination"]) <= 5]
need(f"Among the {len(hq)} high-quality Asgard genomes", "high quality")
need(f"{sum(r['main'] in PERM for r in hq)} are carriers ({pct(sum(r['main'] in PERM for r in hq), len(hq))})",
     "high quality carriers")
dirty = [r for r in asg if r["main"] != "not_detected" and float(r["checkm2_contamination"]) > 5]
need(f"Among the {len(dirty)} with contamination above 5%, {sum(r['main'] in PERM for r in dirty)} are "
     f"({pct(sum(r['main'] in PERM for r in dirty), len(dirty))}). Overall it is "
     f"{pct(len(carriers), count(asg, 'main')[1])}", "contaminated genomes")
need(f"also for {sum(r['lsu_5s_count'] == '0' for r in plain)} of the {len(plain)} Asgard genomes with only",
     "GTDB 5S count, ordinary only")
need(f"is 0 for {sum(r['lsu_5s_count'] == '0' for r in carriers)} of the {len(carriers)} carrier genomes",
     "GTDB 5S count")

# profiles
for label, p in (("Main: built from Asgard 5S genes, permuted ones put back in order", "asgard"),
                 ("Built only from Asgard genes found in ordinary order", "asgard_ord"),
                 ("Rfam's 5S family alone (no Asgard-specific step)", "rfam")):
    A = [r for r in G[p] if r["group"] == "asgard"]
    O = [r for r in G[p] if r["group"] == "other"]
    need(f"| {label} | {of(A, 'main')} | {of(O, 'main')} |", "profile " + p)
main_carriers = {r["accession"] for r in g if r["main"] in PERM}
for p in ("asgard_ord", "rfam"):
    assert {r["accession"] for r in G[p] if r["group"] == "asgard" and r["main"] in PERM} <= main_carriers
need(f"the counts are {count([r for r in G['asgard_ord'] if r['group'] == 'asgard'], 'bits20')[0]} and "
     f"{count([r for r in G['rfam'] if r['group'] == 'asgard'], 'bits20')[0]}", "20 bits, other profiles")
others_any = {r["accession"] for p in G for r in G[p] if r["group"] == "other" and r["main"] in PERM}
others_clean = {r["accession"] for p in G for r in G[p]
                if r["group"] == "other" and r["no_contig_ends"] in PERM}
others_main = {r["accession"] for r in oth if r["main"] in PERM}
need(f"the three profiles together call {len(others_any)} genomes; {len(others_any - others_main)} of them "
     f"are not called with the main profile. {len(others_any) - len(others_clean)} of the {len(others_any)}",
     "others over profiles")
short = {p: count(asg, "main")[0] - count([r for r in G[p] if r["group"] == "asgard"], "main")[0]
         for p in ("asgard_ord", "rfam")}
back20 = {p: count([r for r in G[p] if r["group"] == "asgard"], "bits20")[0]
          - count([r for r in G[p] if r["group"] == "asgard"], "main")[0] for p in ("asgard_ord", "rfam")}
assert all(0.2 <= back20[p] / short[p] <= 0.34 for p in short), (short, back20)

# planted control
P = [r for r in T("planted.tsv")]
group = {r["accession"]: r["group"] for r in g}


def planted(rows, grp, construct):
    rs = [r for r in rows if group[r["accession"]] == grp and r["construct"] == construct]
    return sum(r["result"] == "permuted" for r in rs), len(rs)


base = planted(P, "other", "ordinary")[1]
need(f"{c(base)} genomes outside Asgard have", "planted genomes")
for label, k in (("Break at position 15", "perm15"), ("Break at position 30", "perm30"),
                 ("Break at position 47", "perm47"),
                 ("Break at position 47, with 4 extra letters between the parts", "perm47_loop"),
                 ("Break at position 65", "perm65"), ("Break at position 80", "perm80"),
                 ("Break at position 95", "perm95"), ("Break at position 105", "perm105")):
    a, b = planted(P, "other", k)
    need(f"| {label} | {pct(a, b, 1)} |", "planted " + k)
a, b = planted(P, "other", "ordinary")
need(f"| The ordinary gene, unchanged | {pct(a, b, 1)} ({a} of {c(b)}) |", "planted ordinary")
a, b = planted(P, "other", "tandem0")
need(f"| Two ordinary genes in a row | {pct(a, b, 1)} ({a} of {c(b)}) |", "planted tandem0")
a, b = planted(P, "other", "tandem20")
need(f"| Two ordinary genes 20 letters apart | {pct(a, b, 1)} |", "planted tandem20")
a, b = planted(P, "asgard", "unpermuted")
need(f"is never called permuted ({a} of {b})", "planted unpermuted")
a, b = planted(P, "asgard", "as_found")
need(f"it is called permuted in {a} of {b}", "planted as found")
phylum = {r["accession"]: r["phylum"] for r in g}
per = Counter(), Counter()
for r in P:
    if group[r["accession"]] == "other" and r["construct"] == "perm47":
        per[1][phylum[r["accession"]]] += 1
        per[0][phylum[r["accession"]]] += r["result"] == "permuted"
low = min((k for k in per[1] if per[1][k] >= 10), key=lambda k: per[0][k] / per[1][k])
need(f"{low}, {per[0][low]} of {per[1][low]}", "lowest phylum")
big = sorted((k for k in per[1] if per[1][k] >= 10), key=lambda k: per[0][k] / per[1][k])
assert all(per[0][k] / per[1][k] >= 0.9 for k in big[1:])
need("every other such phylum is at 90% or more", "other phyla")
small = [k for k in per[1] if per[1][k] < 10 and per[0][k] < per[1][k]]
assert small == ["JAADCQ01"] and (per[0]["JAADCQ01"], per[1]["JAADCQ01"]) == (1, 2), small
need("(JAADCQ01) has 1 of 2", "small phylum")
a65, b65 = planted(P, "asgard", "perm65")
a80, b80 = planted(P, "asgard", "perm80")
d80 = planted(T("planted_draw1.tsv"), "asgard", "perm80")
need(f"break at position 65 is found in {pct(a65, b65)} of {b65} genomes, and at position 80 in "
     f"{pct(a80, b80)} ({pct(*d80)} in the second draw)", "planted in Asgard")
a, b = planted(P, "other", "perm65")
assert a / b < 0.5
P1 = T("planted_draw1.tsv")
for k in ("perm15", "perm30", "perm47", "perm47_loop", "perm65", "perm80", "perm95", "perm105",
          "ordinary", "tandem0", "tandem20"):
    a, b = planted(P, "other", k)
    a1, b1 = planted(P1, "other", k)
    assert abs(100 * a / b - 100 * a1 / b1) <= 1.0, k
first = Counter(int(x["first"]) for x in perm_loci)
need(f"Of the {len(perm_loci)} permuted genes found in Asgard genomes, "
     f"{sum(v for k, v in first.items() if 42 <= k <= 48)} start at profile positions 42 to 48 and "
     f"{sum(v for k, v in first.items() if 29 <= k <= 36)} at positions 29 to 36; the largest is "
     f"{max(first)}", "break positions")

# second program
second = {r["accession"]: r for r in T("recount_genomes_calls.tsv")}
same = sum(second[r["accession"]]["call"] == r["main"] for r in g)
need(f"the same call for {c(same)} of the {c(len(g))} genomes", "second program agreement")
need(f"The {len(g) - same} differences", "second program differences")
for label, grp in (("Asgard genomes with a permuted gene", "asgard"),
                   ("Other genomes with a permuted gene", "other")):
    rs = [r for r in g if r["group"] == grp]
    f1 = {r["accession"] for r in rs if r["main"] in PERM}
    f2 = {r["accession"] for r in rs if second[r["accession"]]["call"] in PERM}
    need(f"| {label} | {len(f1)} | {len(f2)} | {len(f1 & f2)} |", "second program " + grp)
car = {(r["group"], r["genomes_with_a_permuted_gene_by"]): int(r["genomes"])
       for r in T("recount_carriers.tsv")}
need(f"| Other genomes with a permuted gene away from contig ends | "
     f"{car[('other', 'first program, not only at a contig end')]} | "
     f"{car[('other', 'second program, not only at a contig end')]} | 0 |", "second program, ends")
dis = T("recount_disagreements.tsv")
only1 = [r for r in dis if r["group"] == "asgard" and r["first_program"] in PERM
         and r["second_program"] not in PERM]
only2 = [r for r in dis if r["group"] == "asgard" and r["second_program"] in PERM
         and r["first_program"] not in PERM]
need(f"Of the {len(only1)} Asgard carriers that only the first program finds", "first only")
hit1 = {r["accession"]: [y for y in loci if y["accession"] == r["accession"] and y["call"] == "permuted"]
        for r in only1}
assert all(len(v) == 1 for v in hit1.values())
longs = sorted(int(v[0]["length"]) for v in hit1.values() if "edge" not in v[0]["flags"])
need(f"{len(longs)} have a gene with a long insertion or overlapping ends (hits of {longs[0]} to "
     f"{longs[-1]} letters)", "first only, long hits")
need(f"and {len(only1) - len(longs)} is a gene at a contig end", "first only, edge")
miss = [y for y in loci if y["accession"] == only2[0]["accession"] and int(y["last"]) > 120]
assert len(miss) == 1
need(f"alignment has only {miss[0]['a']} positions before the middle", "second only, why")
assert len(only2) == 1
need(f"has its break at position {only2[0]['second_break']}", "second only")
jg = T("rna_junction_in_genome.tsv")
assert len(jg) == 4 * 2 * 3 and all(r["places_junction_word"] == "0" for r in jg)
assert sum(int(r["places_word_inside_circle"]) for r in jg) == 8
need("occur in 0 places in the three culture genomes", "junction not in the genomes")

# ------------------------------------------------------------------- RNA
runs = {r["run"]: r for r in T("rna_run_counts.tsv")}
assert all(r["md5_of_both_files_matches"] == "yes" and r["pairs_read"] == r["pairs_in_archive"]
           for r in runs.values())
need(f"{c(int(runs['DRR620298']['pairs_read']))} read pairs for strain HC1", "HC1 pairs")
need(f"picked up again {runs['DRR620298']['reconnects']} times in the HC1 run and "
     f"{runs['DRR620299']['reconnects']} times in the SC1 run", "reconnects")
assert (runs["DRR620298"]["returns_after_damaged_data"], runs["DRR620299"]["returns_after_damaged_data"]) == ("1", "0")
need(f"{c(int(runs['DRR620299']['pairs_read']))} for strain SC1", "SC1 pairs")
NAMES = [("HC1, gene 1", "HC1_5S_1"), ("HC1, gene 2", "HC1_5S_2"),
         ("SC1, gene 1", "SC1_5S_1"), ("SC1, gene 2", "SC1_5S_2")]
circ = {r["gene"]: r for r in T("rna_circles.tsv") if r["circle_length"]}
assert len(circ) == 4
for label, gname in NAMES:
    r = circ[gname]
    extra = " (the main one)" if gname == "HC1_5S_1" else ""
    need(f"| {label}{extra} | {r['circle_length']} | {c(int(r['reads_exact_junction']))} | "
         f"{r['profile_position_last_letter'].lstrip('~')} and "
         f"{r['profile_position_first_letter'].lstrip('~')} |", "circle " + gname)
lens = sorted(int(r["circle_length"]) for r in circ.values())
need(f"the circles are {lens[0]} to {lens[-1]} letters", "circle lengths")
with open(R + "profiles/structure.txt") as fh:
    structure = fh.read().strip()
loop = re.search(r"_+", structure)
need(f"loop C is positions {loop.start() + 1} to {loop.end()}", "loop C")
assert len(structure) == 120

sites = {(r["gene"], r["scope"], r["margin"]): r
         for r in T("rna_sites.tsv") + T("rna_site_variants.tsv")}


def share(a, b):
    return f"{100 * int(a) / int(b):.0f}%"


for label, gname in (NAMES[0], NAMES[2], NAMES[3]):
    r = sites[(gname, "first_2M_pairs", "12")]
    n = r["sense_reads"]
    need(f"| {label} | {n} | {r['cross_junction']} ({share(r['cross_junction'], n)}) | "
         f"{r['cross_gaa']} | {r['cross_closing_loop']} | {float(r['lowest_over_highest']):.2f} | "
         f"{100 * float(r['start_share']):.1f}% | {r['longer_than_one_turn']} "
         f"({share(r['longer_than_one_turn'], n)}) | {r['circle_called']} |", "sites " + gname)
for (gname, scope, margin), r in sites.items():
    if gname != "HC1_5S_2":
        assert r["circle_called"] == "yes", (gname, scope, margin)
w = {gname: sites[(gname, "whole_run", "12")] for _, gname in NAMES}
r = w["HC1_5S_1"]
need(f"{c(int(r['sense_reads']))} reads with {c(int(r['cross_junction']))} "
     f"({share(r['cross_junction'], r['sense_reads'])}) crossing and "
     f"{c(int(r['longer_than_one_turn']))} ({share(r['longer_than_one_turn'], r['sense_reads'])}) going round",
     "HC1 whole run")
for gname, label in (("SC1_5S_1", "SC1 gene 1"), ("SC1_5S_2", "SC1 gene 2")):
    r = w[gname]
    need(f"{c(int(r['sense_reads']))} with {c(int(r['cross_junction']))} "
         f"({share(r['cross_junction'], r['sense_reads'])}) for {label}", "whole run " + gname)
f = lambda scope, m: float(sites[("HC1_5S_1", scope, m)]["lowest_over_highest"])
need(f"falls from {f('first_2M_pairs', '12'):.2f} to {f('first_2M_pairs', '16'):.2f} and "
     f"{f('first_2M_pairs', '20'):.2f}", "HC1 margins")
need(f"{f('whole_run', '20'):.2f} on the whole run at 20", "HC1 whole run margin 20")
need(f"{100 * float(sites[('SC1_5S_1', 'first_2M_pairs', '12')]['start_share']):.1f}% of the reads "
     f"start at the ordinary 5′ end ({100 * float(w['SC1_5S_1']['start_share']):.1f}% over the whole run",
     "SC1 gene 1 start share")
need(f"in 2 million pairs ({sites[('HC1_5S_2', 'first_2M_pairs', '12')]['sense_reads']}); over the "
     f"whole run it has {w['HC1_5S_2']['sense_reads']}, of which {w['HC1_5S_2']['cross_junction']} cross",
     "HC1 gene 2")

ctl = {(r["run"], r["rna"], r["ends"]): r for r in T("rna_controls.tsv")}
HC, SC = "DRR620298", "DRR620299"
table = [("Methanogen's ordinary 5S RNA, HC1 run", HC, "MC2_5S (all copies)", "annotated"),
         ("Methanogen's ordinary 5S RNA, SC1 run", SC, "MC2_5S (all copies)", "annotated"),
         ("RNase P RNA of HC1", HC, "HC1_RNaseP", "annotated"),
         ("RNase P RNA of SC1", SC, "SC1_RNaseP", "annotated"),
         ("Methanogen's RNase P RNA, HC1 run", HC, "MC2_RNaseP", "annotated"),
         ("Methanogen's RNase P RNA, SC1 run", SC, "MC2_RNaseP", "annotated"),
         ("Methanogen's SRP RNA, HC1 run", HC, "MC2_SRP", "annotated"),
         ("Methanogen's SRP RNA, SC1 run", SC, "MC2_SRP", "annotated"),
         ("SRP RNA candidate of HC1", HC, "HC1_SRP_candidate", "from_reads"),
         ("SRP RNA candidate of SC1", SC, "SC1_SRP_candidate", "from_reads")]
for label, run, rna, ends in table:
    r = ctl[(run, rna, ends)]
    reach, joined = int(r["sense_reads_reaching_3prime_end"]), int(r["of_them_joined_to_own_start"])
    tail = "" if joined == 0 else (f" ({100 * joined / reach:.2f}%)" if joined < 100
                                   else f" ({100 * joined / reach:.0f}%)")
    need(f"| {label} | {c(reach)} | {c(joined)}{tail} |", "control " + rna + " " + run)
    if ends == "annotated":
        assert int(ctl[(run, rna, "from_reads")]["of_them_joined_to_own_start"]) == 0
m1, m2 = ctl[(HC, "MC2_5S (all copies)", "annotated")], ctl[(SC, "MC2_5S (all copies)", "annotated")]
need(f"0 of {m1['sense_reads_reaching_3prime_end']} and 0 of {m2['sense_reads_reaching_3prime_end']}",
     "methanogen 5S")
need(f"counted in pairs it is {m1['pairs_reaching_3prime_end']} here in the HC1 run and "
     f"{m2['pairs_reaching_3prime_end']} in the SC1 run", "methanogen 5S pairs")
h = ctl[(HC, "HC1_SRP_candidate", "from_reads")]
need(f"{c(int(h['pairs_reaching_3prime_end']))} pairs reach the end of the candidate and "
     f"{h['reads_joined_any_mate']} reads are joined", "HC1 SRP")
need(f"{h['of_them_joined_to_own_start']} of {c(int(h['sense_reads_reaching_3prime_end']))} for the SRP",
     "HC1 SRP in short")
sc = ctl[(SC, "SC1_SRP_candidate", "from_reads")]
need(f"a {int(sc['end']) - int(sc['start'])}-letter RNA with "
     f"{int(sc['reads_joined_any_mate']) / 1e6:.1f} million end-to-start junction reads", "SC1 SRP")
need(f"joined end to start in {share(sc['of_them_joined_to_own_start'], sc['sense_reads_reaching_3prime_end'])} of the reads",
     "SC1 SRP in short")

circ_all = T("rna_circles.tsv")
own = {s: sum(int(r["reads_end_to_own_start"]) for r in circ.values() if r["gene"].startswith(s))
       for s in ("HC1", "SC1")}
og = T("rna_other_gene.tsv")
col = lambda s, k: sum(int(r[k]) for r in og if r["from_gene"].startswith(s))
need(f"| to its own start | {c(own['HC1'])} | {c(own['SC1'])} |", "own start")
need(f"| to the other gene's start, where both genes have the same letters | "
     f"{col('HC1', 'same_letters_as_own_start')} | {col('SC1', 'same_letters_as_own_start')} |", "same")
need(f"| to the other gene's start, differing only in adapter letters | "
     f"{col('HC1', 'differ_only_by_adapter_letters')} | {col('SC1', 'differ_only_by_adapter_letters')} |",
     "adapter")
need(f"| to the other gene's start, with letters of the other gene | "
     f"{col('HC1', 'with_letters_of_other_gene')} | {col('SC1', 'with_letters_of_other_gene')} |", "other")
other = col("HC1", "with_letters_of_other_gene") + col("SC1", "with_letters_of_other_gene")
total_own = own["HC1"] + own["SC1"]
need(f"That leaves {other} reads ({100 * other / (total_own + other):.1f}% of {c(total_own + other)})",
     "other-gene reads")
need(f"{c(total_own)} junction reads link a gene's end to its own start; {other} have letters",
     "in short junctions")
need(f"for more than {max(int(r['longest_stretch_on_other_gene']) for r in og)} letters", "longest")
back = sum(int(r["of_them_then_back_on_first_gene"]) for r in og)
assert sum(int(r["of_them_then_elsewhere"]) for r in og) == 0
need(f"all {back} that are long enough to tell return", "back")
need(f"(the other {sum(int(r['of_them_read_ends_there']) for r in og)} end", "end there")
assert back + sum(int(r["of_them_read_ends_there"]) for r in og) == other
need(f"none for more than {max(int(r['longest_stretch_on_other_gene']) for r in og)} letters (page",
     "in short, longest")
need(f"other gene for more than {max(int(r['longest_stretch_on_other_gene']) for r in og)} letters.**",
     "heading 12")
need(f"{c(sum(int(r['pairs_end_to_own_start']) for r in circ.values()))} link a gene's end", "pairs")
rem = {s: sum(int(r["reads_circle_removed"]) for r in circ.values() if r["gene"].startswith(s))
       for s in ("HC1", "SC1")}
need(f"in {rem['HC1'] + rem['SC1']} reads the circle's letters are missing", "removed")
need(f"({rem['HC1']} in HC1, {rem['SC1']} in SC1)", "removed per strain")
a, b = circ["SC1_5S_1"]["circle_sequence"], circ["SC1_5S_2"]["circle_sequence"]
shared = next(i for i in range(len(a)) if a[i] != b[i])
need(f"start with the same {shared} letters", "SC1 shared start")

rj = [r for r in T("recount_junctions.tsv") if r["kind"] == "own_start"]
top = {}
for r in rj:
    if r["target"] not in top:
        top[r["target"]] = r
fewer = []
for label, gname in NAMES:
    r = top[gname]
    need(f"| {label} | {c(int(r['reads_second_program']))} | {c(int(r['reads_first_program']))} |",
         "recount " + gname)
    fewer.append(100 * (1 - int(r["reads_second_program"]) / int(r["reads_first_program"])))
need(f"{min(fewer):.0f}% to {max(fewer):.0f}% fewer", "recount difference")
nxt = {}
for r in T("recount_junctions.tsv"):
    if r["kind"] == "next_gene" and r["run"][-3:] + r["target"] not in nxt:
        nxt[r["run"][-3:] + r["target"]] = r["reads_second_program"]
need(f"({nxt['298HC1_5S_1']} in HC1, {nxt['299SC1_5S_1']} in SC1 from gene 1", "recount, next gene")
r1 = sites[("HC1_5S_1", "first_2M_pairs", "12")]
need(f"({share(r1['cross_junction'], r1['sense_reads'])} against {share(675, 983)})", "junction share")
need(f"({share(r1['longer_than_one_turn'], r1['sense_reads'])} against the page's \"at least\" "
     f"{share(171, 983)})", "more than one turn")
need(f"{min(fewer):.0f}% to {max(fewer):.0f}% lower", "recount difference, in short")
reg = T("rna_regions.tsv")
low = min(int(r["read2_sense"]) / int(r["read2_all"]) for r in reg if int(r["read2_all"]) > 100)
need(f"at least {int(low * 1000) / 10:.1f}% of the second reads", "strandedness")

# ------------------------------------------------------------- "In short"
a, b = count(asg, "main")
a2, b2 = count(oth, "main")
need(f"found in {a} of {b} Asgard genomes with a 5S gene (page: 235 of 347) and in {a2} of {c(b2)} "
     f"genomes of other archaea", "in short, headline")
need(f"with whole genes only it is {of(oth, 'whole_genes')}", "in short, whole genes")
need(f"{of(H, 'main')} in the Heimdall group", "in short, Heimdall")
need(f"({len(aw_tandem)} genomes outside Asgard)", "in short, as written")
per_profile = [count([r for r in G[p] if r["group"] == "asgard"], "main")[0] for p in G]
need(f"({min(per_profile)} to {max(per_profile)})", "in short, profiles")
need(f"({min(per_profile)} to {max(per_profile)}, finding 6)", "limitations, profiles")
need(f"same call for {c(same)} of the {c(len(g))} genomes and junction counts", "in short, second program")
need(f"A genome without a 5S gene found ({sum(r['main'] == 'not_detected' for r in asg)} Asgard genomes, "
     f"{sum(r['main'] == 'not_detected' for r in oth)} others)",
     "limitations, not found")

bad = [(t, w) for t, w, ok in checks if not ok]
for t, w in bad:
    print(f"NOT IN README ({w}): {t}")
print(f"{len(checks) - len(bad)} of {len(checks)} numbers found in the README")
sys.exit(1 if bad else 0)
