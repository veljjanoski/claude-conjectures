"""Check the README's numbers against the result tables.

Recomputes each number from the tables in results/ (from the row-level tables
where there is one, with its own code, not from the scripts' printed
summaries), formats it as the README does, and reports any the README does
not contain.

Usage, from the cc228 folder:
    python -I scripts/check_readme.py
"""
import csv
import re
import statistics
import sys
from collections import Counter, defaultdict

R = "results/full_"
TARGET = ("AAG", "AAGC")


def T(name):
    with open(R + name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


readme = re.sub(r"\s+", " ", open("README.md", encoding="utf-8").read().replace("−", "-"))
checks = []


def need(text, why):
    checks.append((text, why, text in readme))


def c(n):
    return f"{n:,}"


def sites(field):
    return [int(p.split(":")[0]) for p in field.split(",") if p not in (".", "")]


def has(field, lo=0, hi=3, word=None):
    for p in field.split(","):
        if p in (".", ""):
            continue
        gap, w = p.split(":")[:2]
        if lo <= int(gap) <= hi and (word is None or w == word):
            return True
    return False


# ---- genomes, gene rules
genomes = T("genomes.tsv")
genes = T("genes.tsv")
reps = T("repeats.tsv")
rank = {"strict": 0, "main": 1, "loose": 2}
best = {}
for g in genes:
    a = g["accession"]
    if a not in best or rank[g["rule"]] < rank[best[a]]:
        best[a] = g["rule"]
n_strict = sum(v == "strict" for v in best.values())
n_main = sum(v in ("strict", "main") for v in best.values())
need(c(len(genomes)) + " genomes", "genomes in the full set")
need(f"| strict | both parts score 100 or more | {n_strict} |", "strict genomes")
need(f"| {n_main} |", "main genomes")
need(f"| loose | main, or a partial match | {len(best)} |", "loose genomes")
need(f"The {n_strict} strict genomes", "strict genomes in text")
need(f"the other {n_main - n_strict} score lower", "main-only genomes")
census = {r["what"]: int(r["count"]) for r in T("census_summary.tsv")}
need(c(census["genomes scanned"]) + " representative genomes", "census size")
role = {g["accession"]: "gene" if best.get(g["accession"]) in ("strict", "main")
        else "fragment" if g["accession"] in best else "control" for g in genomes}
n_control = sum(v == "control" for v in role.values())
need(f"controls are {c(n_control)} genomes", "control genomes")

# ---- finding 2 and its variants, from the repeat table
target = [r for r in reps if r["class"] in TARGET]


def count(rule="main", near=5000, min_len=20, lo=0, hi=3, word=None):
    col = "distance_" + rule
    genome_role = {a: ("gene" if (b in ("strict",) if rule == "strict" else
                                  b in ("strict", "main") if rule == "main" else True)
                       else "fragment") for a, b in best.items()}
    n = Counter()
    gen = set()
    cgen = set()
    for r in target:
        if int(r["length"]) < min_len:
            continue
        a = r["accession"]
        ro = genome_role.get(a, "control")
        s = has(r["sites"], lo, hi, word)
        if ro == "gene" and r[col] != "" and int(r[col]) <= near:
            n["near"] += 1
            n["near_site"] += s
            gen.add(a)
        elif ro == "control":
            n["control"] += 1
            n["control_site"] += s
            cgen.add(a)
    return n, len(gen), len(cgen)


n, g_near, g_ctrl = count()
need(f"{n['near_site']} of {n['near']} AAG/AAGC repeats near the gene", "headline near")
need(f"{n['control_site']} of {n['control']} such repeats", "headline control")
need(f"| Near repeats with a half-site | 177 of 181 | {n['near_site']} of {n['near']} |", "table near")
need(f"| Control repeats with a half-site | 25 of 138 | {n['control_site']} of {n['control']} |", "table control")
need(f"| 123 of 165 | {g_near} of {n_main} |", "gene genomes with near repeat")
need(f"| 107 of 2,057 | {g_ctrl} of {c(n_control)} |", "control genomes with repeat")
need(f"({100 * n['near_site'] / n['near']:.0f}%; the page: 177 of 181)", "near percent")
need(f"({100 * n['control_site'] / n['control']:.0f}%; the page: 25 of 138)", "control percent")
for label, kw in (("main (gap 0 to 3)", {}), ("gap -2 to 3 (half-site may overlap the repeat)", dict(lo=-2)),
                  ("gap 0 to 1", dict(hi=1)), ("gap 0 to 8", dict(hi=8)), ("TTGC only", dict(word="TTGC")),
                  ("strict gene rule", dict(rule="strict")), ("loose gene rule", dict(rule="loose")),
                  ("near = 3 kb", dict(near=3000)), ("repeats of 15+ letters", dict(min_len=15)),
                  ("repeats of 25+ letters", dict(min_len=25))):
    m, _, _ = count(**kw)
    need(f"| {label} | {m['near_site']} of {m['near']} | {m['control_site']} of {m['control']} |", label)
m, _, _ = count(lo=-2)
need(f"{m['near_site']} of {m['near']} ({100 * m['near_site'] / m['near']:.0f}%) against "
     f"{m['control_site']} of {m['control']} ({100 * m['control_site'] / m['control']:.0f}%)", "overlap reading")
need(f"({100 * m['near_site'] / m['near']:.0f}% and {100 * m['control_site'] / m['control']:.0f}%)", "overlap percents")

loci = T("loci.tsv")
full = [r for r in loci if r["complete_flanks"] == "1"]
need(f"| 57 of 66 | {sum(int(r['repeats_within_5kb']) > 0 for r in full)} of {len(full)} |", "loci complete flanks")
campy = [r for r in full if r["phylum"] == "p__Campylobacterota"]
need(f"| 0 of 5 | {sum(int(r['repeats_within_5kb']) > 0 for r in campy)} of {len(campy)} |", "Campylobacterota loci")
tax = {r["accession"]: r["gtdb_taxonomy"].split(";") for r in
       csv.DictReader(open("data/_listing/full_set.tsv", encoding="utf-8"), delimiter="\t")}
campy_genomes = [a for a, v in role.items() if v == "gene" and tax[a][1] == "p__Campylobacterota"]
near_genomes = {r["accession"] for r in target if int(r["length"]) >= 20 and role[r["accession"]] == "gene"
                and r["distance_main"] != "" and int(r["distance_main"]) <= 5000}
need(f"none of the {len(campy_genomes)} Campylobacterota genomes", "Campylobacterota genomes")
assert not (set(campy_genomes) & near_genomes)

# ---- finding 3
for row in T("shuffle.tsv"):
    if (row["shuffle"], row["letters_shuffled"], row["gap_lo"], row["gap_hi"]) == ("dinuc", "50", "0", "3"):
        text = (f"{row['observed_with_site']} of {row['repeats']} | {float(row['shuffled_mean']):.1f} "
                f"({row['shuffled_2.5pct']} to {row['shuffled_97.5pct']}) |")
        if row["place"] in ("near", "control"):
            need(text, "shuffle " + row["place"])
        if row["place"] == "near":
            need(f"about {float(row['shuffled_mean']):.0f} of {row['repeats']} with a half-site", "shuffle in short")
for row in T("other.tsv"):
    if row["repeats"] == "other units, whole genome" and row["genomes"].split()[0] in ("control", "gene"):
        need(f"{100 * int(row['with_site_gap_0_3']) / int(row['count']):.1f}%", "other units " + row["genomes"])
        need(f"({c(int(row['with_site_gap_0_3']))} of {c(int(row['count']))})", "other units " + row["genomes"])
ctrl_site = [r for r in target if int(r["length"]) >= 20 and role[r["accession"]] == "control" and has(r["sites"])]
inside = sum(r["coding"] == "coding" and r["sense"] == "1" for r in ctrl_site)
need(f"{inside} of the {len(ctrl_site)} lie inside a gene on its coding strand", "control sites inside genes")

# ---- finding 4
fam = defaultdict(Counter)
phy = defaultdict(Counter)
for r in target:
    if int(r["length"]) < 20:
        continue
    a = r["accession"]
    f, p = tuple(tax[a][:5]), tax[a][1]
    s = has(r["sites"])
    if role[a] == "gene" and r["distance_main"] != "" and int(r["distance_main"]) <= 5000:
        fam[f]["near"] += 1
        fam[f]["near_site"] += s
        phy[p]["near"] += 1
        phy[p]["near_site"] += s
    elif role[a] == "control":
        fam[f]["control_site"] += s
gene_fams = {tuple(tax[a][:5]) for a, v in role.items() if v == "gene"}
ctrl_fams = {tuple(tax[a][:5]) for a, v in role.items() if v == "control"}
gene_phyla = {tax[a][1] for a, v in role.items() if v == "gene"}
need(f"{sum(fam[f]['near'] > 0 for f in gene_fams)} of the {len(gene_fams)} families with the gene", "families near")
need(f"and {sum(fam[f]['near_site'] > 0 for f in gene_fams)} have one with a half-site", "families site")
need(f"{sum(fam[f]['near_site'] > 0 for f in gene_fams)} of the {len(gene_fams)} families", "families in short")
need(f"in the {len(ctrl_fams)} families with control genomes, "
     f"{sum(fam[f]['control_site'] > 0 for f in ctrl_fams)} have", "control families")
n_phy = sum(phy[p]["near_site"] > 0 for p in gene_phyla)
need(f"{n_phy} of the {len(gene_phyla)} phyla with the gene show", "phyla")
need(f"{n_phy} of the {len(gene_phyla)} phyla that have the gene", "phyla in short")
ps = phy["p__Pseudomonadota"]
need(f"Pseudomonadota give {ps['near_site']} of {ps['near']}", "Pseudomonadota")
need(f"all other phyla together {n['near_site'] - ps['near_site']} of {n['near'] - ps['near']}", "other phyla")

# ---- finding 5
near = [r for r in target if int(r["length"]) >= 20 and role[r["accession"]] == "gene"
        and r["distance_main"] != "" and int(r["distance_main"]) <= 5000]
aagc = [r for r in near if r["class"] == "AAGC"]
aag = [r for r in near if r["class"] == "AAG"]
need(f"{len(aagc)} are AAGC repeats and {len(aag)} are AAG repeats", "units")
close = [r for r in aagc if r["side"] == "downstream" and r["same_strand"] == "1" and 1 <= int(r["distance_main"]) <= 500]
need(f"{len(close)} lie within 500 letters downstream", "AAGC close")
need(f"{sum(r['coding'] == 'noncoding' for r in close)} of those outside any gene", "AAGC noncoding")
down = [r for r in aag if r["side"] == "downstream" and r["same_strand"] == "1" and r["coding"] == "coding"
        and r["sense"] == "1"]
need(f"{len(down)} lie downstream on the gene's strand inside", "AAG downstream")
cod = [r for r in near if r["coding"] == "coding"]
non = [r for r in near if r["coding"] == "noncoding"]
need(f"inside a gene {sum(has(r['sites']) for r in cod)} of {len(cod)}", "near coding")
need(f"outside genes {sum(has(r['sites']) for r in non)} of {len(non)}", "near noncoding")

# ---- finding 6
gl = T("group_loci.tsv")
scored = [r for r in gl if r["scored"] == "1"]
need(f"({len(scored)} of {len(gl)})", "scored loci")
gt = {(r["reading"], r["scored"]): r for r in T("groups.tsv")}
e = gt[("exploratory, any locus", "half-site")]
need(f"| {e['groups_with_site']} of {e['groups']} | {float(e['dinuc_shuffle_mean_groups']):.1f}; {e['dinuc_max']} |", "exploratory")
for key, page in (("half-site", '"enriched", no count'), ("half-site with GG", '"enriched", no count'),
                  ("half-site, not at AAG or AAGC repeats", "8 of 60")):
    s = gt[("strict", key)]
    mean = s["dinuc_shuffle_mean_groups"]
    need(f"| {page} | {s['groups_with_site']} of {s['groups']} | {mean}; {s['dinuc_max']} |", "strict " + key)
by40 = defaultdict(list)
for r in scored:
    by40[r["group_40"]].append(int(r["site: strict"]))
sizes = sorted(((len(v), sum(v)) for v in by40.values()), reverse=True)
need(f"one group of {sizes[0][0]} has {sizes[0][1]}", "largest group")
need(f"One group of {sizes[2][0]} loci and one of {sizes[4][0]}", "groups without sites")
assert sizes[2][1] <= 1 and sizes[4][1] == 0, sizes[:6]
need(f"on {len(by40)} groups", "strict groups")

# ---- finding 7
cr = T("codon_repeats.tsv")
coding = [r for r in cr if r["coding"] == "coding" and r["permuted_rate"] != ""]
obs = statistics.mean(int(r["site"]) for r in coding)
perm = statistics.mean(float(r["permuted_rate"]) for r in coding)
need(f"{obs:.2f} against {perm:.2f} ({len(coding)} repeats)", "codon permutation")
need(f"gives {obs:.2f} against {perm:.2f} after shuffling codons", "codon permutation in short")
grp = defaultdict(list)
for r in coding:
    grp[r["group"]].append(r)
go = statistics.mean(statistics.mean(int(r["site"]) for r in v) for v in grp.values())
gp = statistics.mean(statistics.mean(float(r["permuted_rate"]) for r in v) for v in grp.values())
need(f"The same, as means over {len(grp)} groups | | {go:.2f} against {gp:.2f} |", "codon groups")
tt = [r for r in cr if r["codon_before_ala"]]
n_tt = sum(r["codon_before_ala"].endswith("TT") for r in tt)
need(f"| 521 of 521 | {n_tt} of {len(tt)} |", "TT codon")
pooled = sum(int(r["same_aa_tt"]) for r in tt) / sum(int(r["same_aa_all"]) for r in tt)
per = statistics.mean(int(r["same_aa_tt"]) / int(r["same_aa_all"]) for r in tt if int(r["same_aa_all"]))
need(f"| 29% | {100 * pooled:.0f}% pooled; {100 * per:.0f}% as a mean per repeat |", "TT elsewhere")
nc = [r for r in cr if r["coding"] == "noncoding" and r["shuffled_rate"] != ""]
need(f"{statistics.mean(int(r['site']) for r in nc):.2f} against "
     f"{statistics.mean(float(r['shuffled_rate']) for r in nc):.2f} "
     f"({len(nc)} repeats, {len({r['group'] for r in nc})} groups)", "noncoding")

# ---- finding 8
hr = T("homolog_regions.tsv")
need(f"The {sum(r['is_query'] == '1' for r in hr)} genes that hold", "query genes")
for place, label in (("control genome", "control genomes"), ("gene genome, elsewhere", "gene genomes, away from the gene"),
                     ("fragment genome", "genomes with a partial match only")):
    rows = [r for r in hr if r["place"] == place]             # regions with a repeat
    total = next(int(r["homolog_regions"]) for r in T("homolog_summary.tsv") if r["place"] == place)
    need(f"| {label} | {c(total)} | {sum(int(r['with_site']) > 0 for r in rows)} |", "homologs " + place)

# ---- finding 9
away = {r["what"]: (int(r["count"]), int(r["with_half_site_or_with_such_a_repeat_within_5kb"])) for r in T("away.tsv")}
k = "genome with the gene: same contig, more than 5 kb away"
need(f"| genome with the gene: same contig, more than 5 kb away | {away[k][1]} of {away[k][0]} |", "same contig")
k2 = "genome with the gene: on a contig without a copy"
need(f"| genome with the gene: on a contig without a copy | {away[k2][1]} of {away[k2][0]} |", "other contig")
k3 = "genome with a partial match only: within 5 kb of it"
need(f"| genome with a partial match only: within 5 kb of it | {away[k3][1]} of {away[k3][0]} |", "near partial")
rest = [v for kk, v in away.items() if kk.startswith("genome with a partial match only") and kk != k3]
need(f"| genome with a partial match only: elsewhere | {sum(v[1] for v in rest)} of {sum(v[0] for v in rest)} |",
     "partial elsewhere")
need(f"So {away[k][1] + away[k2][1] + away[k3][1] + sum(v[1] for v in rest)} repeats with a half-site", "away total")
for kind, text in (("both parts, weak or short", "weak scores on both parts ({1} of {0})"),
                   ("nuclease part only", "the nuclease part alone ({1} of {0})"),
                   ("DNA-binding part only", "rarely have one ({1} of {0})")):
    need(text.format(*away[kind]), "partial " + kind)

# ---- finding 10, from the pair table
pairs = T("strain_pairs.tsv")
copies_log = {r["what"]: int(r["count"]) for r in T("strain_copies_log.tsv")}
need(f"({copies_log['other genomes searched']} genomes;", "strain genomes")
found, missing = copies_log["locus found in an other genome"], copies_log["locus not found in an other genome"]
need(f"({missing} of {c(found + missing)} searches found no copy)", "copy searches")
need(f"exact run of the unit ({copies_log['of them: repeat not an exact run of the unit']})", "impure copies")


def sel(kind, lo, hi, min_len=18, max_len=None):
    out = []
    for p in pairs:
        if p["kind"] != kind or not lo <= int(p["flank_mismatches"]) <= hi:
            continue
        ml = float(p["mean_length"])
        if ml < min_len or (max_len is not None and ml > max_len):
            continue
        if (p["neither_has_gene"] if kind == "control" else p["both_have_gene"]) != "1":
            continue
        out.append(p)
    return out


def share(rows):
    d = defaultdict(list)
    for p in rows:
        d[p["locus"]].append(int(p["differ"]))
    return (statistics.mean(sum(v) / len(v) for v in d.values()) if d else float("nan")), len(d)


a = sel("near, half-site", 1, 9)
need(f"| 88 of 147 | {sum(int(p['differ']) for p in a)} of {len(a)} ({share(a)[1]} loci) |", "pairs 1-9")
(s1, n1), (s2, n2) = share(sel("near, half-site", 0, 0)), share(sel("control", 0, 0))
need(f"{100 * s1:.0f}% against {100 * s2:.0f}% ({n1} and {n2} loci)", "identical flanks")
need(f"mean of {100 * s1:.0f}% of comparisons per locus against {100 * s2:.0f}%", "identical flanks in short")
need(f"({n1} near the gene)", "loci in short")
(s3, n3), (s4, n4) = share(sel("near, half-site", 1, 3)), share(sel("control", 1, 3))
need(f"{100 * s3:.0f}% against {100 * s4:.0f}% ({n3} and {n4} loci)", "1-3 differences")
need(f"({100 * s3:.0f}% against {100 * s4:.0f}%, {n3} loci against {n4}; the page: 44% against 34%)", "1-3 in short")
med = lambda kind: statistics.median(float(p["mean_length"]) for p in sel(kind, 0, 0))  # noqa: E731
need(f"(median {med('control'):.0f} letters against {med('near, half-site'):.0f})", "median lengths")
need(f"only {share(sel('near, half-site', 1, 9, 18, 36))[1]} loci here have them", "pre-set loci")
need(f"this re-run has {share(sel('near, half-site', 1, 9, 18, 36))[1]} loci at a half-site", "pre-set loci, finding")
# the one-random-pair counts come from the summary table (seeded draw)
summ = {(r["lengths"], r["flank_mismatches"], r["kind"]): r for r in T("strain_summary.tsv")}


def one(lengths, band, kind, unit="loci"):
    r = summ[(lengths, band, kind)]
    if unit == "loci":
        return f"{r['loci_whose_one_random_pair_differs']} of {r['loci']}"
    return f"{r['species_whose_one_random_pair_differs']} of {r['species']}"


need(f"{one('mean length 18-36', '1-9', 'near, half-site')} against "
     f"{one('mean length 18-36', '1-9', 'near, other')} loci", "pre-set comparison")
need(f"differ in length in {one('mean length 18+', '0', 'near, half-site')} cases", "identical, half-site loci")
need(f"control loci in {one('mean length 18+', '0', 'control')}", "identical, control loci")
need(f"other repeats near the gene in {one('mean length 18+', '0', 'near, other')}", "identical, other loci")
need(f"{one('mean length 18+', '0', 'near, half-site', 'species')} against "
     f"{one('mean length 18+', '0', 'control', 'species')} controls", "species level")
r = summ[("mean length 20+", "0", "near, half-site vs control (one pair per locus)")]
need(f"{one('mean length 20+', '0', 'near, half-site')} against {one('mean length 20+', '0', 'control')} loci "
     f"(odds ratio {float(r['odds_ratio']):.2f}, {float(r['ci_low']):.2f} to {float(r['ci_high']):.2f}, "
     f"P = {float(r['fisher_p']):.3f}; "
     f"{one('mean length 20+', '0', 'near, half-site', 'species')} against "
     f"{one('mean length 20+', '0', 'control', 'species')} species, P = "
     f"{float(summ[('mean length 20+', '0', 'near, half-site vs control (one pair per species)')]['fisher_p']):.2f})",
     "length-matched")

# ---- finding 11
pl = T("planted.tsv")[-1]
total = int(pl["planted_with_site"]) + int(pl["planted_without_site"])
assert pl["accession"] == "all" and int(pl["found_with_site"]) + int(pl["found_without_site"]) == total
assert int(pl["planted_found_at_planted_length"]) == total and pl["unexpected_repeats"] == "0"
assert pl["repeats_already_there"] == pl["of_them_unchanged"]
need(f"{c(total)} repeats were inserted into {len(T('planted.tsv')) - 1} real", "planted")

# ---- finding 12
text = open("results/recount_comparison.txt").read()
compared = sum(int(x) for x in re.findall(r"(\d+) compared", text))
differ = int(re.search(r"TOTAL DIFFERENCES: (\d+)", text).group(1))
need(f"{c(compared)} values were compared and {c(compared - differ)} agree", "second program")

bad = [x for x in checks if not x[2]]
for text, why, _ in bad:
    print("NOT IN README:", why, "->", text)
print(f"{len(checks) - len(bad)} of {len(checks)} numbers found in the README")
sys.exit(1 if bad else 0)
