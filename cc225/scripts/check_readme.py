"""Check the README's numbers against the result tables.

Recomputes each number from the tables in results/ (from the row-level tables
where there is one, with its own code, not from the scripts' printed
summaries), formats it as the README does, and reports any the README does
not contain. Numbers that only exist as summaries (random draws, the chance
and planted controls) are read from the summary tables.

The page's own figures quoted in the README are checked against the saved
page text, data/page225.md, when that file is there (it is not in the
repository).

Usage, from the cc225 folder:
    python -I scripts/check_readme.py
"""
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

R = "results/full_"
QUADS = ("dn_same", "dn_anti", "up_same", "up_anti")


def T(name):
    with open(R + name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def flat(text):
    return re.sub(r"\s+", " ", text.replace("−", "-"))


readme = flat(open("README.md", encoding="utf-8").read())
checks = []


def need(text, why):
    checks.append((text, why, flat(text) in readme))


def c(n):
    return f"{n:,}"


def pct(a, b, d=1):
    return f"{100 * a / b:.{d}f}%"


# ---------------------------------------------------------------- finding 1
genomes = {g["accession"]: g for g in T("genomes.tsv")}
arrays = T("arrays.tsv")
sites = T("sites.tsv")
reps = {a for a, g in genomes.items() if g["set"] == "gtdb-rep"}
with_arr = {a["accession"] for a in arrays}
n_set = Counter(g["set"] for g in genomes.values())

need(f"| Genomes searched | 5,463 | {c(len(genomes))} |", "genomes")
need(f"| Arrays | 881 | {c(len(arrays))} |", "arrays")
need(f"| Genomes with arrays | 469 | {c(len(with_arr))} |", "genomes with arrays")
need(f"{c(len(arrays))} arrays in {len(with_arr)} of {c(len(genomes))} genomes", "in short: arrays")
need(f"| One genome per species: genomes with arrays | 282 of 4,065 | {len(with_arr & reps)} of {c(len(reps))} |",
     "reps with arrays")
need(f"{len(with_arr & reps)} of {c(len(reps))} genomes have arrays here, 282 of 4,065 on the page", "in short: reps")
need(f"{c(n_set['gtdb-rep'])} GTDB r232 species representatives of the order Flavobacteriales; "
     f"{n_set['gtdb-genus']} other GTDB genomes", "list parts")
need(f"{n_set['ncbi-genus']} NCBI assemblies of those genera that are not in GTDB ({c(len(genomes))})", "ncbi part")
need(f"{c(n_set['gtdb-genus'] + n_set['ncbi-genus'])} of the genomes are further genomes of five genera", "further genomes")
need(f"The {n_set['ncbi-genus']} assemblies not in GTDB", "ncbi part in limitations")
n_atyp = sum(g["ncbi_atypical"] == "1" for g in genomes.values())
need(f"{n_atyp} are flagged atypical by NCBI", "atypical")
need(f"without the {n_atyp} assemblies NCBI flags as atypical", "atypical row")

named = "GCF_042140175.1 GCF_014610845.1 GCF_050617775.1 GCF_002899895.1 GCF_031846445.1 GCF_047345145.1 " \
        "GCF_010993815.1 GCF_051669215.1 GCF_965228305.1 GCF_017313105.1 GCF_017313275.1 GCA_947488005.1 " \
        "GCF_044596045.1 GCF_003075045.1".split()
need(f"| Page-named assemblies with an array | 14 | {sum(a in with_arr for a in named)} of {len(named)} |", "named")
need(f"All {sum(a in with_arr for a in named)} genomes the page names have arrays", "named, in short")

kind = Counter()
fam_arr = Counter()
for a in arrays:
    m, ch = int(a["marine"]), int(a["chryseo"])
    kind["marine" if ch == 0 else "chryseo" if m == 0 else "mixed"] += 1
    fam_arr[genomes[a["accession"]]["family"]] += 1
need(f"Of the {c(len(arrays))} arrays, {c(kind['marine'])} are made of the marine variant only, {kind['chryseo']} of the "
     f"*Chryseobacterium* variant only, and {kind['mixed']} of both", "array kinds")
need(f"{c(fam_arr['Flavobacteriaceae'])} arrays are in the family Flavobacteriaceae, nearly all of the marine variant, "
     f"and {fam_arr['Weeksellaceae']} in Weeksellaceae", "arrays by family")
assert fam_arr["Flavobacteriaceae"] + fam_arr["Weeksellaceae"] == len(arrays)

GENERA = ("Flagellimonas", "Maribacter", "Aquimarina", "Croceitalea", "Chryseobacterium")
tot, having = Counter(), Counter()
for a, g in genomes.items():
    b = g["genus"].split("_")[0]
    b = b if b in GENERA else "other"
    tot[b] += 1
    having[b] += a in with_arr
for g in GENERA:
    need(f"| *{g}* | {c(tot[g])} | {having[g]} |", "genus " + g)
need(f"| all other genera | {c(tot['other'])} | {having['other']} |", "other genera")

in_arr = [s for s in sites if s["array"] != "0"]
out_arr = [s for s in sites if s["array"] == "0"]
need(f"{c(len(sites))} repeats were called, {c(len(in_arr))} of them in arrays", "repeats")
need(f"The other {c(len(out_arr))} are probably mostly chance look-alikes "
     f"({c(sum(s['mismatches'] == '2' for s in out_arr))} have two mismatches", "repeats outside arrays")
per = Counter(s["accession"] for s in out_arr)
vals = sorted(per.get(a, 0) for a in genomes)
med = (vals[(len(vals) - 1) // 2] + vals[len(vals) // 2]) / 2
need(f"a genome has {med:g} of them at the median", "median outside arrays")
need(f"{c(len(out_arr))} repeats are called outside arrays", "limitations: look-alikes")
need(f"({sum(int(g['dropped_overlaps']) for g in genomes.values())} were dropped in the whole set)", "overlaps dropped")

chance = {r["control"]: r for r in T("census_chance.tsv")}
ch = chance["all repeats put at random places"]
need(f"100 times, {ch['arrays_mean']} arrays form on average (at most {ch['arrays_max']}), against "
     f"{c(len(arrays))} observed", "chance arrays")
assert ch["draws"] == "100"

variants = {r["rule"]: r for r in T("census_variants.tsv")}
assert int(variants["page rule: <=2 mismatches, AT, 4 kb start to start, >=3"]["arrays"]) == len(arrays)
for rule, label in (("<=1 mismatch", "at most 1 mismatch"), ("exact match only", "exact match only"),
                    ("<=3 mismatches", "at most 3 mismatches"), ("<=2 mismatches, AT not required", "AT not required"),
                    ("2 kb apart", "at most 2 kb apart"), ("8 kb apart", "at most 8 kb apart"),
                    ("two or more repeats", "two or more repeats"), ("four or more repeats", "four or more repeats"),
                    ("arrays of one variant class only", "one variant per array")):
    v = variants[rule]
    need(f"| {label} | {c(int(v['arrays']))} | {c(int(v['genomes_with_arrays']))} |", "rule: " + label)
need(f"| the page's rule (main) | {c(len(arrays))} | {len(with_arr)} |", "rule: main")
# two of the alternative rules can be recomputed from the row tables
four = [a for a in arrays if int(a["repeats"]) >= 4]
assert len(four) == int(variants["four or more repeats"]["arrays"])
assert len({a["accession"] for a in four}) == int(variants["four or more repeats"]["genomes_with_arrays"])

# ---------------------------------------------------------- findings 2 and 3
ssr = T("ssr.tsv")
groups = {(r["accession"], r["gene"]): r for r in T("ssr_groups.tsv")}
intact = [r for r in ssr if r["intact"] == "1"]
assert len(intact) == len(groups)
n_groups = len({r["group62"] for r in groups.values()})
sel_groups = Counter(r["group62"] for r in groups.values() if r["array_associated"] == "1")
label_of = {r["group62"]: r["label"] for r in groups.values()}
need(f"There are {c(len(intact))} intact small serine recombinase genes, in {n_groups} groups", "intact genes, groups")
assert len(sel_groups) == 4
mar = sorted((n for g, n in sel_groups.items() if label_of[g] == "marine"), reverse=True)
chr_ = sorted((n for g, n in sel_groups.items() if label_of[g] == "chryseo"), reverse=True)
need(f"two marine ({mar[0]} and {mar[1]} genes) and two in *Chryseobacterium* ({chr_[0]} and {chr_[1]} genes)",
     "group sizes")


def quads(rows):
    q = Counter()
    for r in rows:
        for k in QUADS:
            q[k] += int(r[k + "_marine"]) + int(r[k + "_chryseo"])
    return q["dn_same"], q["dn_anti"] + q["up_same"] + q["up_anti"]


def row(label, rows, n_loci=True):
    a, b = quads(rows)
    loci = f" {c(len(rows))} |" if n_loci else ""
    return f"| {label} |{loci} {c(a)} | {c(b)} | {pct(a, a + b)} |"


flanked = [r for r in intact if r["complete_flanks"] == "1"]
key = lambda r: (r["accession"], r["gene"])
sel = [r for r in flanked if groups[key(r)]["array_associated"] == "1"]
rest = [r for r in flanked if groups[key(r)]["array_associated"] != "1"]
need(row("Re-run: four groups", sel), "four groups")
need(row("– marine groups", [r for r in sel if groups[key(r)]["label"] == "marine"]), "marine groups")
need(row("– *Chryseobacterium* groups", [r for r in sel if groups[key(r)]["label"] == "chryseo"]), "chryseo groups")
need(row("– one genome per species", [r for r in sel if r["accession"] in reps]), "four groups, reps")
a, b = quads(sel)
need(f"{c(a)} repeats lie after the gene on its strand and {b} elsewhere ({pct(a, a + b)}; the page: 615 and 16, 97.5%)",
     "in short: position")
v40 = None  # filled below, once the locus table is read
share_main = pct(a, a + b)
a, b = quads(flanked)
need(f"| All intact small serine recombinase genes, no group chosen ({c(len(flanked))} loci) | {c(a)} | {b} | "
     f"{pct(a, a + b)} |", "no selection")
need(f"the split is {c(a)} against {b} ({pct(a, a + b)}; random genes:", "in short: no selection")
a_sel = quads(sel)[0]
need(f"{c(a_sel)} of those {c(a)} repeats are at the four groups", "in short: share of the four groups")
need(f"Of the {c(a)} repeats in the first row, {c(a_sel)} are at the four groups", "finding 3: share of the four groups")
fr = [r for r in flanked if r["accession"] in reps]
a, b = quads(fr)
need(f"| – one genome per species ({len(fr)} loci) | {a} | {b} | {pct(a, a + b)} |", "no selection, reps")
a, b = quads(rest)
need(f"| Such genes outside the four groups ({c(len(rest))} loci) | {a} | {b} | {pct(a, a + b)} |", "outside groups")
a_all_rest, b_all_rest = a, b
by_g = defaultdict(list)
for r_ in rest:
    by_g[groups[key(r_)]["group62"]].append(r_)
full = sorted((quads(v)[0] for v in by_g.values() if quads(v)[0] >= 5 and quads(v)[1] == 0), reverse=True)
assert len(full) == 3
need(f"have five or more repeats and all of them after the gene on its strand "
     f"({full[0]}, {full[1]} and {full[2]} repeats)", "small groups with the bias")
rr = [r for r in rest if r["accession"] in reps]
a, b = quads(rr)
need(f"| – one genome per species ({len(rr)} loci) | {a} | {b} | {pct(a, a + b)} |", "outside groups, reps")
need(f"with one genome per species, {a} against {b} together (the page's nearest control: 12 against 23)",
     "in short: outside")
# without atypical assemblies
na = [r for r in sel if genomes[r["accession"]]["ncbi_atypical"] != "1"]
a, b = quads(na)
need(f"| without the {n_atyp} assemblies NCBI flags as atypical | 4 | {c(a)} | {b} |", "without atypical")

ctrl = [r for r in T("control_genes.tsv") if r["complete_flanks"] == "1"]
q = Counter()
for r in ctrl:
    for k in QUADS:
        q[k] += int(r[k])
a, b = q["dn_same"], q["dn_anti"] + q["up_same"] + q["up_anti"]
need(f"| Random genes, 20 per genome ({c(len(ctrl))} loci) | {a} | {c(b)} | {pct(a, a + b)} |", "random genes")
need(f"random genes: {pct(a, a + b)})", "in short: random genes")

locus = {r["set_of_loci"].strip(): r for r in T("locus_counts.tsv")}
for name, label in (("array-associated groups, clustering at 40% identity (3 groups)", "groups at 40% identity | 3"),
                    ("array-associated groups, clustering at 50% identity (4 groups)", "groups at 50% identity | 4"),
                    ("array-associated groups, clustering at 80% identity (8 groups)", "groups at 80% identity | 8"),
                    ("array-associated groups, threshold 3 arrays in 2 species (4 groups)", "3 arrays in 2 species | 4"),
                    ("array-associated groups, threshold 10 arrays in 5 species (4 groups)", "10 arrays in 5 species | 4")):
    v = locus[name]
    need(f"| {label} | {c(int(v['dn_same']))} | {v['not_dn_same']} |", "choice: " + label)
shares_ = [float(v["pct_dn_same"]) for k_, v in locus.items() if k_.startswith("array-associated groups")]
need(f"little with the identity level ({min(shares_)}% to {max(shares_)}%, finding 2)", "limitations: share")
assert f"{max(shares_)}%" == share_main
nloci = [int(v["loci"]) for k_, v in locus.items() if k_.startswith("array-associated groups")]
need(f"the number of loci counted changes more ({min(nloci)} to {max(nloci)})", "limitations: loci")

held = T("heldout.tsv")
loo = [r for r in held if r["control"] == "leave-one-genus-out" and r["split_or_genus"] != "ALL GENERA ADDED"]
a = sum(int(r["dn_same"]) for r in loo)
b = sum(int(r[k]) for r in loo for k in QUADS[1:])
n = sum(int(r["loci_counted"]) for r in loo)
need(f"| Groups chosen without one genus, counted in that genus ({n} loci) | {a} | {b} | {pct(a, a + b)} |",
     "leave one genus out")
assert not any(r["split_or_genus"] == "Chryseobacterium" for r in loo)
splits = [r for r in held if r["control"] == "species-split" and r["split_or_genus"].isdigit()]
same = sum(r["groups_selected"] == "8" for r in splits)
shares = {r["pct_dn_same"] for r in splits if r["groups_selected"] == "8"}
assert len(shares) == 1
need(f"{same} of {len(splits)} splits chose the same four groups in both halves, so the count hardly moved "
     f"({shares.pop()}%)", "species split")

# array ends, recomputed from the arrays table
intact_ids = {key(r) for r in intact}


def sides(field, acc):
    out = []
    for item in filter(None, field.split(";")):
        gi, dist, side, state, kind_ = item.split(":")
        if (acc, gi) in intact_ids:
            out.append((gi, side))
    return out


def ends(subset):
    both = [a for a in arrays if a["assessed_10kb"] == "1" and a["assessed_10kb_after"] == "1"
            and (subset is None or a["accession"] in subset)]
    k = Counter()
    for a in both:
        b = sides(a["ssr_genes_within_10kb_upstream"], a["accession"])
        f = sides(a["ssr_genes_within_10kb_after_last_repeat"], a["accession"])
        k["before" if b and not f else "after" if f and not b else "both" if b else "neither"] += 1
        k["before_same"] += any(s == "same" for _, s in b)
        k["before_anti"] += any(s == "anti" for _, s in b)
    return len(both), k


n_all, k_all = ends(None)
n_rep, k_rep = ends(reps)
need(f"| Arrays with 10,000 letters on both sides | {n_all} | {n_rep} |", "array ends: arrays")
need(f"| Gene before the first repeat only | {k_all['before']} | {k_rep['before']} |", "array ends: before")
need(f"| Gene after the last repeat only | {k_all['after']} | {k_rep['after']} |", "array ends: after")
need(f"| Both | {k_all['both']} | {k_rep['both']} |", "array ends: both")
need(f"| Neither | {k_all['neither']} | {k_rep['neither']} |", "array ends: neither")
assert k_all["before_anti"] == 0
need(f"All {k_all['before_same']} arrays with such a gene before them have one on the array's strand", "array ends: strand")
assert k_all["before_same"] == k_all["before"] + k_all["both"]
need(f"of {n_all} arrays with enough sequence at both ends, an intact gene of this kind, of any group, lies only "
     f"before the first repeat at {k_all['before']} and only after the last repeat at {k_all['after']} "
     f"({k_all['neither']} have none at either end)",
     "in short: array ends")

# ---------------------------------------------------------------- finding 4
def upstream(subset):
    ass = [a for a in arrays if a["assessed_10kb"] == "1" and (subset is None or a["accession"] in subset)]
    w = [a for a in ass if sides(a["ssr_genes_within_10kb_upstream"], a["accession"])]
    in_sel = [a for a in w if any(groups[(a["accession"], gi)]["array_associated"] == "1"
                                  for gi, _ in sides(a["ssr_genes_within_10kb_upstream"], a["accession"]))]
    anyssr = [a for a in ass if a["ssr_genes_within_10kb_upstream"]]
    return len(ass), len(w), len(in_sel), len(anyssr)


n1, w1, s1, any1 = upstream(None)
n2, w2, s2, any2 = upstream(reps)
need(f"| Arrays assessed | 618 | {n1} | {n2} |", "arrays assessed")
need(f"| No intact gene of the array-linked groups within 10,000 letters before | 476 (77.0%) | "
     f"{n1 - s1} ({pct(n1 - s1, n1)}) | {n2 - s2} ({pct(n2 - s2, n2)}) |", "arrays without group gene")
need(f"| No intact small serine recombinase gene of any group | – | {n1 - w1} ({pct(n1 - w1, n1)}) | "
     f"{n2 - w2} ({pct(n2 - w2, n2)}) |", "arrays without any intact gene")
need(f"| An intact gene of the array-linked groups before | 142 | {s1} | {s2} |", "arrays with group gene")
need(f"{any1} of the {n1} arrays have a serine recombinase gene before them", "arrays with any gene")
need(f"{n1 - s1} of {n1} arrays with enough sequence before them have no intact gene of the four groups within "
     f"10,000 letters ({pct(n1 - s1, n1)}; the page: 476 of 618, 77.0%)", "in short: arrays without gene")

# ---------------------------------------------------------------- finding 5
has_sel = {r["accession"] for r in intact if groups[key(r)]["array_associated"] == "1"}
has_ssr = {r["accession"] for r in intact}


def cooc(having, subset):
    w = [a for a in subset if a in having]
    wo = [a for a in subset if a not in having]
    wa, woa = sum(a in with_arr for a in w), sum(a in with_arr for a in wo)
    return wa, len(w), woa, len(wo)


wa, w, woa, wo = cooc(has_sel, set(genomes))
need(f"has an array in {wa} of {w} cases ({pct(wa, w)}); a genome without one in {woa} of {c(wo)} ({pct(woa, wo)})",
     "co-occurrence")
wa, w, woa, wo = cooc(has_sel, reps)
need(f"With one genome per species: {wa} of {w} ({pct(wa, w)}) against {woa} of {c(wo)} ({pct(woa, wo)})",
     "co-occurrence, reps")
wa, w, woa, wo = cooc(has_ssr, set(genomes))
need(f"it is {wa} of {c(w)} ({pct(wa, w)}) against {woa} of {c(wo)} ({pct(woa, wo)})", "co-occurrence, any gene")

# ---------------------------------------------------------------- finding 6
loci = T("halfsite_loci.tsv")


def le(v, k):
    return v != "" and int(v) <= k


def hs(rows, own, other, k=3):
    return sum(le(r[own + "_mismatches"], k) for r in rows), sum(le(r[other + "_mismatches"], k) for r in rows)


def cell(n, total):
    return f"{n} ({pct(n, total)})"


marine = [r for r in loci if r["group"] == "array-associated SSR groups, marine"]
chry = [r for r in loci if r["group"] == "array-associated SSR groups, chryseo"]
o, x = hs(marine, "marine", "chryseo")
need(f"| Re-run: both marine groups | {len(marine)} | {cell(o, len(marine))} | {cell(x, len(marine))} |", "half-site marine")
need(f"at {o} of {len(marine)} loci of the two marine groups ({pct(o, len(marine))}; the other variant: "
     f"{pct(x, len(marine))}; the page: 88% and 2%)", "in short: half-site marine")
by = defaultdict(list)
for r in marine:
    by[r["group62"]].append(r)
for i, (g, rows) in enumerate(sorted(by.items(), key=lambda kv: -len(kv[1])), 1):
    o, x = hs(rows, "marine", "chryseo")
    need(f"| – marine group {i} | {len(rows)} | {cell(o, len(rows))} | {x} |", f"half-site marine group {i}")
mr = [r for r in marine if r["set"] == "gtdb-rep"]
o, x = hs(mr, "marine", "chryseo")
need(f"| – one genome per species | {len(mr)} | {cell(o, len(mr))} | {cell(x, len(mr))} |", "half-site marine reps")
by = defaultdict(list)
for r in chry:
    by[r["group62"]].append(r)
(g1, main_c), (g2, second_c) = sorted(by.items(), key=lambda kv: -len(kv[1]))
o, x = hs(main_c, "chryseo", "marine")
need(f"| Re-run: main *Chryseobacterium* group | {len(main_c)} | {cell(o, len(main_c))} | {cell(x, len(main_c))} |",
     "half-site main chryseo")
need(f"it is {o} of {len(main_c)} ({pct(o, len(main_c))}; the other variant: {pct(x, len(main_c))})",
     "in short: half-site chryseo")
o2, x2 = hs(second_c, "chryseo", "marine")
need(f"| Re-run: second *Chryseobacterium* group | {len(second_c)} | {o2} | {x2} |", "half-site second chryseo")
need(f"has none with three mismatches allowed ({o2} of {len(second_c)})", "in short: second chryseo")
o4, x4 = hs(second_c, "chryseo", "marine", 4)
need(f"With four allowed, {o4} of {len(second_c)} loci match its own variant and {x4} of {len(second_c)} the marine one",
     "second chryseo, 4 mm")
o, x = hs(chry, "chryseo", "marine")
need(f"| Re-run: both *Chryseobacterium* groups | {len(chry)} | {cell(o, len(chry))} | {cell(x, len(chry))} |",
     "half-site both chryseo")
# wrong strand
fm = sum(le(r["forward_marine_mismatches"], 3) for r in marine), sum(le(r["forward_chryseo_mismatches"], 3) for r in marine)
fc = sum(le(r["forward_marine_mismatches"], 3) for r in chry), sum(le(r["forward_chryseo_mismatches"], 3) for r in chry)
need(f"wrong strand) – marine groups | {len(marine)} | {cell(fm[0], len(marine))} | {fm[1]} |", "wrong strand marine")
need(f"wrong strand – *Chryseobacterium* groups | {len(chry)} | {cell(fc[0], len(chry))} | {cell(fc[1], len(chry))} |",
     "wrong strand chryseo")
for g, label in (("other intact SSR genes, Flavobacteriaceae", "Other intact small serine recombinase genes, Flavobacteriaceae"),
                 ("other intact SSR genes, Weeksellaceae", "Other intact small serine recombinase genes, Weeksellaceae"),
                 ("random genes, Flavobacteriaceae", "Random genes, Flavobacteriaceae"),
                 ("random genes, Weeksellaceae", "Random genes, Weeksellaceae")):
    rows = [r for r in loci if r["group"] == g]
    m_, c_ = hs(rows, "marine", "chryseo")
    need(f"| {label} | {c(len(rows))} | {cell(m_, len(rows))} | {cell(c_, len(rows))} |", "half-site control: " + g)

mm = [r for r in marine if le(r["marine_mismatches"], 3)]
cm = [r for r in main_c if le(r["chryseo_mismatches"], 3)]


def dist(rows, cls):
    d = sorted(int(r[cls + "_distance"]) for r in rows)
    return d[0], d[-1], d[len(d) // 2] if len(d) % 2 else (d[len(d) // 2 - 1] + d[len(d) // 2]) / 2


lo, hi, md = dist(mm, "marine")
need(f"{lo} to {hi} letters before the gene in the marine groups (median {md:g})", "marine distance")
lo, hi, md = dist(cm, "chryseo")
need(f"{lo} to {hi} in the main *Chryseobacterium* group (median {md:g})", "chryseo distance")
nm, nc = Counter(r["marine_next2"] for r in mm), Counter(r["chryseo_next2"] for r in cm)
assert sum(nm.values()) == nm["GT"] + nm["AC"] + nm["GC"]
need(f"The {len(mm)} marine matches are followed by GT ({nm['GT']}), AC ({nm['AC']}) or GC ({nm['GC']}), never by AT",
     "marine next two letters")
need(f"Of the {len(cm)} *Chryseobacterium* matches, {nc['AC']} are followed by AC and {nc['AT']} by AT",
     "chryseo next two letters")
called = [r for r in mm if r["marine_is_called_repeat"]] + [r for r in cm if r["chryseo_is_called_repeat"]]
assert len(called) == 1 and called[0]["chryseo_next2"] == "AT" and nc["AT"] == 1
need("that one is the only match that is also a called repeat", "matches that are called repeats")
weeks = [r for r in loci if r["group"] == "other intact SSR genes, Weeksellaceae"]
by = defaultdict(list)
for r in weeks:
    by[r["group62"]].append(r)
g, rows = max(by.items(), key=lambda kv: sum(le(r["marine_mismatches"], 3) for r in kv[1]))
n = sum(le(r["marine_mismatches"], 3) for r in rows)
need(f"{n} of the {len(rows)} loci of a Weeksellaceae group match the *marine* variant", "the other look-alike group")
need(f"most of the {sum(le(r['marine_mismatches'], 3) for r in weeks)} matches in the Weeksellaceae control row",
     "share of that row")
gt = {r["group62"]: r for r in T("group_table.tsv")}
assert gt[g]["arrays_owned"] == "0", "that group owns arrays"

# ---------------------------------------------------------------- finding 7
cas = {r["anchor_set"]: r for r in T("cassette_summary.tsv")}


def crow(name):
    r = cas[name]
    return r, f"{r['pct_identity_10_before_repeat']}% ({r['range_over_draws_before'].replace('-', '–')})", \
        f"{r['pct_identity_7_after_AT']}% ({r['range_over_draws_after'].replace('-', '–')})"


r, b, a = crow("marine repeats in arrays, no further repeat within 320 after the AT")
need(f"| 315 | {r['families_with_a_pair']} | 33–35% | {b} | 85–87% | {a} |", "cassettes: arrays")
need(f"{r['pct_identity_10_before_repeat']}% identical in the 10 letters before the repeat and "
     f"{r['pct_identity_7_after_AT']}% in the 7 letters after it (the page: 33–35% and 85–87%), in "
     f"{r['families_with_a_pair']} families (the page: 315)", "in short: cassettes")
need(f"Unrelated repeats give {r['unrelated_pct_before']}% and {r['unrelated_pct_after']}%", "unrelated")
assert r["draws"] == "20" and all(x["common_words_skipped"] == "0" for x in cas.values())
r, b, a = crow("marine repeats, all")
need(f"| 500 | {r['families_with_a_pair']} | 33–35% | {b} | 85–87% | {a} |", "cassettes: marine all")
need(f"In {r['pct_pairs_fewer_than_6_of_7_after_AT']}% of pairs (marine, all)", "fewer than six of seven")
need(f"for all marine repeats it is {r['pct_identity_10_before_repeat']}% and {r['pct_identity_7_after_AT']}%",
     "in short: marine all")
need(f"just outside the page's ranges on both sides ({r['pct_identity_10_before_repeat']}% and "
     f"{r['pct_identity_7_after_AT']}%)", "marine all against the page's ranges")
assert float(r["pct_identity_10_before_repeat"]) > 35 and float(r["pct_identity_7_after_AT"]) < 85
fam_all, anchors_all = r["families_with_a_pair"], int(r["unique_usable_anchors"])
r, b, a = crow("both variants, one genome per species (GTDB representatives)")
need(f"| about 150 | {r['families_with_a_pair']} | 27% | {b} | 66–75% | {a} |", "cassettes: reps")
need(f"The numbers of families differ too ({r['families_with_a_pair']} against about 150)", "families, reps")
need(f"for both variants with one genome per species I get {r['pct_identity_10_before_repeat']}% and "
     f"{r['pct_identity_7_after_AT']}%, the page 27% and 66–75%",
     "in short: reps")
for name, label in (("marine repeats, one genome per species (GTDB representatives)", "Marine, one genome per species"),
                    ("Chryseobacterium repeats, all", "*Chryseobacterium*, all")):
    r = cas[name]
    need(f"| {label} | – | {r['families_with_a_pair']} | – | {r['pct_identity_10_before_repeat']}% | – | "
         f"{r['pct_identity_7_after_AT']}% |", "cassettes: " + label)
for name, label in (("CONTROL mirror: marine repeats, sides swapped", "Sides swapped: alike before, different after"),
                    ("CONTROL look-alike places far from repeats (marine sequences)",
                     "Look-alike places far from any repeat, same rule"),
                    ("CONTROL look-alike places, sides swapped", "Look-alike places, sides swapped")):
    r = cas[name]
    need(f"| {label} | {r['families_with_a_pair']} | {r['pct_identity_10_before_repeat']}% | "
         f"{r['pct_identity_7_after_AT']}% |", "cassette control: " + label)
la = cas["CONTROL look-alike places far from repeats (marine sequences)"]
need(f"({la['families_with_a_pair']} families from {c(int(la['unique_usable_anchors']))} places, against {fam_all} "
     f"from {c(anchors_all)} repeats)", "look-alike sizes")
need(f"finds {la['families_with_a_pair']} families and no step", "in short: look-alike")
prof = {(r["anchor_set"], r["position"]): r["pct_identity"] for r in T("cassette_profile.tsv")}
need(f"Identity is {prof[('marine repeats, all', '-1')]}% at the last letter before the repeat and "
     f"{prof[('marine repeats, all', '+1')]}% at the first letter after the AT", "the step")

# ---------------------------------------------------------------- finding 8
two = T("two_arrays.tsv")


def shared(g1, g2):
    return [r for r in two if r["genome_1"] == g1 and r["genome_2"] == g2 and r["order"] == "different order"]


s = shared("GCF_042140175.1", "GCF_965228305.1")
assert len(s) == 1 and s[0]["count"] == "3"
p1, p2 = s[0]["positions_in_array_1"].split(), s[0]["positions_in_array_2"].split()
need(f"in positions {p1[0]}, {p1[1]} and {p1[2]} of one array and {p2[0]}, {p2[1]} and {p2[2]} of the other",
     "two long arrays")
s = shared("GCF_017313105.1", "GCF_017313275.1")
assert len(s) == 1 and s[0]["count"] == "3"
tot4 = [r for r in two if r["genome_1"] == "GCF_042140175.1" and r["item"] == "shared single-copy cassettes"]
assert tot4[0]["count"] == "4"      # three between the two long arrays and "a fourth" with another array
none = [r for r in two if r["genome_1"] == "GCA_947488005.1" and r["item"] == "shared single-copy cassettes"]
assert none[0]["count"] == "0"
size = {(a["accession"], a["array"]): int(a["repeats"]) for a in arrays}
long_ = sorted(((int(a["repeats"]), a["accession"]) for a in arrays
                if sides(a["ssr_genes_within_10kb_upstream"], a["accession"])), reverse=True)
assert long_[0][1] == "GCA_947493175.1" and {long_[1][1], long_[2][1]} == {"GCF_042140175.1", "GCF_965228305.1"}
assert long_[1][0] == long_[2][0]
need(f"both long arrays have {long_[1][0]} repeats; one array with such a gene before it is longer "
     f"({long_[0][0]} repeats, in {long_[0][1]})", "longest arrays")

# ---------------------------------------------------------------- finding 9
comp = Path(R + "recount_comparison.txt")
if comp.exists():
    text = comp.read_text(encoding="utf-8")
    m = re.search(r"(\d+) counts compared, all identical", text)
    g = re.search(r"genome by genome \([^)]*\): (\d+) of (\d+) identical", text)
    if m and g:
        need(f"its {m.group(1)} counts equal the main program's", "second program: counts")
        need(f"On all {c(int(g.group(2)))} genomes", "second program: genomes")
        need(f"its per-genome counts match in all {c(int(g.group(1)))} genomes", "second program: per genome")
        assert g.group(1) == g.group(2)
    else:
        checks.append(("second program comparison", "the comparison reports a difference", False))
else:
    checks.append(("second program comparison", "results/full_recount_comparison.txt is missing", False))

planted = {(r["construct"], r["measure"]): int(r["count"]) for r in T("planted.tsv")}
true = [k for k in planted if k[0].startswith("true array") and k[1] == "arrays expected"]
n_true = sum(planted[k] for k in true)
exact = sum(planted[(k[0], "arrays called exactly as planted")] for k in true)
decoys = sorted({k[0] for k in planted if k[0].startswith("decoy")})
assert len(decoys) == 5 and all(planted[(d, "arrays called touching the construct")] == 0 for d in decoys)
assert planted[("whole contig", "calls that are neither planted nor there before")] == 0
assert planted[("whole contig", "of those, lost after planting")] == 0
n_gen = [r for r in T("planted.tsv") if r["construct"] == "genomes used"]
need(f"All {exact} planted arrays were called exactly", "planted arrays")
assert exact == n_true
need(f"{n_gen[0]['count'] if n_gen else '?'} real genomes, with five kinds of decoy", "planted genomes")

# ---------------------------------------------------------------- the page
page = Path("data/page225.md")
quotes = ["5,463", "881 arrays in 469 genomes", "615 repeats lay downstream on the same strand, compared with only 16",
          "12 repeats downstream, compared with 23", "5 repeats downstream, compared with 6", "97.5%", "45.5%",
          "34.3%", "(206 loci)", "(181 loci)", "476 of 618", "2,465 genomes", "2,998", "at 88% compared with 2%",
          "(133 loci)", "(120 loci)", "33–35%", "85–87%", "31–33%", "315 sequence families",
          "500 at all repeats", "about 150 families", "27% before the repeat and 66–75% after the AT",
          "4,065 flavobacterial species genomes, 282 of which have arrays", "at least 170 marine cassettes",
          "94–95%", "About 4,000 reads", "99 runs from 85 strains", "79,600", "24 genome pairs", "86 pairs",
          "share three single-copy cassettes in a different order", "about a quarter of families",
          "were recognized by one catalytic motif", "far outranked every other protein family",
          "Assembly GCF_965228305.1 and 17 further genomes with arrays derive from ENA studies whose data are made "
          "available by their depositors subject to the Tree of Life Open Data Release Policy, as do other genomes "
          "among those searched."]
if page.exists():
    ptext = flat(page.read_text(encoding="utf-8"))
    for qt in quotes:
        checks.append((qt, "page text", flat(qt) in ptext))
    need(quotes[-1], "the page's data note, quoted in the README")
    assert 2465 + 2998 == 5463 and 476 + 142 == 618
    for a_, b_, s_ in ((615, 16, "97.5"), (5, 6, "45.5"), (12, 23, "34.3"), (476, 618 - 476, "77.0")):
        assert f"{100 * a_ / (a_ + b_):.1f}" == s_
else:
    print("data/page225.md is not here: the page's own figures were not checked")

bad = [(t, w) for t, w, ok in checks if not ok]
print(f"{len(checks)} numbers checked, {len(checks) - len(bad)} found")
for t, w in bad:
    print(f"  MISSING ({w}): {t}")
sys.exit(1 if bad else 0)
