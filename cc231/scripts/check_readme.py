"""Check the README's numbers against the result tables.

Recomputes each number from the tables in results/ and data/_listing/ (from the row-level
tables where there is one, with its own code, not from the scripts' printed summaries),
formats it as the README does, and reports any the README does not contain. If the saved page
text is present (data/page/page.txt, not kept in the repository), it also checks that every
page number the README quotes is on the page.

Usage, from the cc231 folder:
    python -I scripts/check_readme.py
"""
import csv
import math
import os
import re
import sys
from collections import Counter, defaultdict

R = "results/"
L = "data/_listing/"


def T(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def norm(text):
    return re.sub(r"\s+", " ", text.replace("\u2212", "-"))


readme = norm(open("README.md", encoding="utf-8").read())
checks = []


def need(text, why):
    checks.append((text, why, norm(text) in readme))


def c(n):
    return f"{n:,}"


def fisher(a, b, cc, d):
    """Two-sided Fisher's exact test on [[a, b], [cc, d]] (own code, not summary.py's)."""
    n1, n2, k = a + b, cc + d, a + cc
    logf = [0.0]
    for i in range(1, n1 + n2 + 1):
        logf.append(logf[-1] + math.log(i))

    def lp(x):
        return (logf[n1] - logf[x] - logf[n1 - x] + logf[n2] - logf[k - x] - logf[n2 - k + x]
                - logf[n1 + n2] + logf[k] + logf[n1 + n2 - k])
    obs = lp(a)
    return sum(math.exp(lp(x)) for x in range(max(0, k - n2), min(n1, k) + 1) if lp(x) <= obs + 1e-9)


def fp(p):
    if p >= 0.001:
        return f"{p:.2g}"
    m, e = f"{p:.1e}".split("e")
    return f"{m}e-{abs(int(e))}"


# ---- 1. genomes
allg = T(L + "cyano_all.tsv")
rep = T(L + "ncbi_report.tsv")
log = T(L + "fetch_log.tsv")
size = Counter(r["species"] for r in allg)
need(f"{c(len(allg))} genomes in that class, in {c(len(size))} species", "finding 1")
ok = sum(1 for r in log if r["status"] == "ok")
need(f"All {c(ok)} were downloaded", "finding 1: fetch log")
assert ok == len(allg) == len(log)
notes = Counter()
for r in rep:
    n = r["genome_notes"].lower()
    notes["metagenome" if "metagenome" in n else "single cell" if "single" in n else "isolate"] += 1
need(f"{c(notes['metagenome'])} are from a metagenome, {c(notes['single cell'])} from a single cell and "
     f"{c(notes['isolate'])} from neither", "finding 1: NCBI labels")
multi = [s for s, n in size.items() if n >= 2]
need(f"{c(len(multi))} species have two or more genomes ({c(sum(size[s] for s in multi))} genomes)", "finding 1")

# ---- 2 to 5. census
cen = {r["count"]: int(r["value"]) for r in T(R + "census.tsv")}
states = T(R + "locus_states.tsv")


def st(**kw):
    return sum(int(r["gene_ends"]) for r in states if all(r[k] == str(v) for k, v in kw.items()))


total = st()
assert total == cen["GUN4-type gene ends (signature + stop + GUN4 profile)"]
ends = cen["gene ends with a signature match (one per stop codon, or frame leaving the contig)"]
off = cen["gene ends whose frame runs off the contig"]
nopf = cen["gene ends without the GUN4 profile"]
assert ends - off - nopf == total
need(f"**2. {c(total)} GUN4-type gene ends; the page has 27,622.**", "finding 2")
need(f"read {c(cen['signature matches (six reading frames)'])} times", "finding 2")
need(f"That is {c(ends)} gene ends", "finding 2")
need(f"{c(off)} of them run off their contig before a stop codon, and {c(nopf)} more do not match", "finding 2")
need(f"The remaining {c(total)} lie in {c(cen['genomes with at least one GUN4-type gene end'])} of the "
     f"{c(cen['genomes scanned'])} genomes", "finding 2")
need(f"without one the count is {c(ends - off)}", "finding 2")
m0, m1, m2 = (cen[f"motif copies with {i} mismatches"] for i in (0, 1, 2))
assert m0 + m1 + m2 == cen["motif copies (at most 2 mismatches)"] and m0 + m1 == cen["motif copies with at most 1 mismatch"]
need(f"{c(m0 + m1 + m2)} copies of the motif with at most two mismatches: {c(m0)} exact, {c(m1)} with one "
     f"mismatch and {c(m2)} with two", "finding 3")
need(f"my count with at most one mismatch is {c(m0 + m1)}", "finding 3")
chance = T(R + "motif_chance.tsv")
assert chance[0]["pattern"] == "page motif"
assert [int(chance[0][f"copies_{i}_mismatch"]) for i in (0, 1, 2)] == [m0, m1, m2], "chance table and census disagree"
scr = chance[1:]
for i, word in ((0, "exact"), (1, "one"), (2, "two")):
    vals = sorted(int(r[f"copies_{i}_mismatch"]) for r in scr)
    need(f"{c(vals[0])} to {c(vals[-1])} with {word}" if i else f"{c(vals[0])} to {c(vals[-1])} exact", f"finding 3: scrambled, {word}")
need(f"{len(scr)} scrambled orders", "finding 3")
need(f"An intact, facing Y1 gene follows {c(st(y1_state='intact'))} of the {c(total)} gene ends", "finding 4")
need(f"{st(y1_state='cut')} more are cut by a contig end, {st(y1_state='remnant')} have a remnant and "
     f"{c(st(y1_state='none'))} have none", "finding 4")
need(f"A motif copy follows {c(st(motif=1))} gene ends: {st(y1_state='intact', motif=1)} of the "
     f"{st(y1_state='intact')} with intact Y1 and {c(st(y1_state='none', motif=1))} of those with none", "finding 4")
need(f"The conserved tail is found at {c(st(tail=1))} gene ends, {c(st(y1_state='none', motif=0, tail=1))} of them "
     f"with no Y1 and no motif", "finding 4")
rt = {f: cen[f"motif copies with at most 1 mismatch and a reverse transcriptase hit within {f} letters"]
      for f in ("2,000", "5,000", "10,000")}
need(f"Of the {c(m0 + m1)} copies with at most one mismatch, {rt['2,000']} have a match to the reverse "
     f"transcriptase profile within 2,000 letters, {rt['5,000']} within 5,000 and {rt['10,000']} within 10,000",
     "finding 5")
need(f"Of all {c(m0 + m1 + m2)} copies, {cen['motif copies with a reverse transcriptase hit within 10,000 letters']} "
     f"have one within 10,000 letters", "finding 5")
need(f"{rt['2,000']} of {c(m0 + m1)} motif copies with at most one mismatch have such a gene within 2,000 letters, "
     f"{rt['10,000']} within 10,000", "in short: reverse transcriptase")
need(f"| {rt['2,000']} of {c(m0 + m1)} within 2,000 letters, {rt['10,000']} within 10,000 |", "page table: RT")

# ---- 6. species table, from the per-species rows
sc = T(R + "species_calls.tsv")
calls = T(R + "replacement_calls.tsv")
cls = defaultdict(list)
for r in sc:
    cls[r["y1_class"]].append(r)


def row(cl):
    rows = cls[cl]
    return (len(rows), sum(int(r["replacement_locus_pairs"]) > 0 for r in rows),
            sum(int(r["locus_pairs"]) for r in rows), sum(int(r["replacement_locus_pairs"]) for r in rows),
            sum(int(r["haplotype_pairs"]) for r in rows), sum(int(r["replacement_haplotype_pairs"]) for r in rows))


label = {"intact": "Intact", "cut": "Cut by a contig end", "remnant": "Remnant", "motif": "Motif alone",
         "none": "Neither", "none+tail": "Neither, with the conserved tail (part of the row above)"}
for cl, name in label.items():
    need("| " + name + " | " + " | ".join(c(x) for x in row(cl)) + " |", f"finding 6: row {cl}")
for cl in ("intact", "cut", "remnant", "motif", "none"):
    n_calls = sum(1 for r in calls if r["y1_class"] == cl)
    assert n_calls == row(cl)[5], (cl, n_calls, row(cl))
I, N = row("intact"), row("none")
need(f"{I[1]} of {I[0]} species show a replacement beside an intact, facing Y1 gene", "in short")
need(f"{N[1]} of {N[0]} species show one", "in short")
need(f"Beside a Y1 remnant it is {row('remnant')[1]} of {row('remnant')[0]}, and beside the motif alone "
     f"{row('motif')[1]} of {row('motif')[0]}", "in short")
anyc = {r["species"] for r in sc}
need(f"{len(anyc)} of the {len(multi)} species with two or more genomes have a comparable pair", "finding 6")
p_none = fisher(I[1], I[0] - I[1], N[1], N[0] - N[1])
need(f"neither, P = {fp(p_none)}", "finding 6")
need(f"on {I[1]} of {I[0]} against {N[1]} of {N[0]} gives P = {fp(p_none)}", "in short: P")
for cl, text in (("motif", "motif alone, P = "), ("none+tail", "neither with tail, P = "), ("remnant", "remnant, P = ")):
    r_ = row(cl)
    need(text + fp(fisher(I[1], I[0] - I[1], r_[1], r_[0] - r_[1])), f"finding 6: P {cl}")
assert fp(fisher(8, 40, 1, 559)) == "7.2e-9" and fp(fisher(8, 40, 3, 557)) == "1.2e-7" and fp(fisher(8, 40, 0, 114)) == "3.8e-5"
need("its P of 7.2e-9 with the same function", "finding 6: the page's P from the page's counts")
T_ = row("none+tail")
need(f"| Narrowed control | 0 of 114, P = 3.8e-5 | {T_[1]} of {T_[0]}, P = "
     f"{fp(fisher(I[1], I[0] - I[1], T_[1], T_[0] - T_[1]))} |", "page table: narrowed control")
assert row("cut")[4] == 0
need(f"| {row('intact')[4]} beside intact Y1, {row('remnant')[4]} beside a remnant, "
     f"{c(row('motif')[4] + row('none')[4])} with neither or the motif alone |", "page table: haplotype pairs")
need(f"| {I[1]} of {I[0]} |", "page table: intact")
need(f"| {row('remnant')[1]} of {row('remnant')[0]} |", "page table: remnant")
need(f"| {N[1]} of {N[0]} (two of them 30 letters or longer) |", "page table: neither")

# ---- 7. the species beside intact Y1
called = {cl: sorted(r["species"] for r in cls[cl] if int(r["replacement_locus_pairs"]) > 0) for cl in cls}
for r in cls["intact"]:
    if int(r["replacement_locus_pairs"]) > 0:
        need(f"| *{r['species'][3:]}* | {size[r['species']]} | {r['locus_pairs']} | {r['replacement_locus_pairs']} | "
             f"{r['haplotype_pairs']} | {r['replacement_haplotype_pairs']} | "
             f"{len(r['genomes_in_replacements'].split(','))} |", f"finding 7: {r['species']}")
page_genera = {"Nodularia", "Pseudanabaena", "Sphaerospermopsis", "Limnospira", "Leptolyngbya_A",
               "Thermoleptolyngbya", "JAAFJU01", "JBEAPM01"}
genera = {s[3:].split()[0] for s in called["intact"]}
assert genera - page_genera == {"Microcystis"} and page_genera <= genera
ia = [r for r in calls if r["y1_class"] == "intact"]
short = sorted(min(int(r["letters_a"]), int(r["letters_b"])) for r in ia)
start = sorted(int(r["start_after_signature"]) for r in ia)
end = sorted(int(r["end_before_stop_codon_end"]) for r in ia)
need(f"The replaced stretches are {short[0]} to {short[-1]} letters long", "finding 7")
need(f"start {start[0]} to {start[-1]} letters after the signature", "finding 7")
assert end[0] < 0 and end[1] > 0
need(f"all but one end {end[1]} to {end[-1]} letters before the end of the stop codon", "finding 7")
one_pair = sum(1 for r in cls["intact"] if int(r["replacement_haplotype_pairs"]) == 1)
assert one_pair == 6
need("Six of the nine species rest on a single replaced pair of haplotypes", "finding 7")
iso = [r for r in ia if r["isolate_a"] == "1" and r["isolate_b"] == "1"]
assert {r["species"][3:].split()[0] for r in iso} == {"Nodularia", "Leptolyngbya_A", "Thermoleptolyngbya"}
need(f"In {len(iso)} of the {len(ia)} replaced haplotype pairs both genomes are isolates", "finding 7")
nomotif = [r for r in ia if r["motif_a"] == "0" and r["motif_b"] == "0"]
need(f"yes: {len(nomotif)} of the {len(ia)} replaced haplotype pairs", "page table: without motif")
mc = [r for r in ia if "Microcystis aeruginosa_C" in r["species"]]
assert len(mc) == 1 and mc[0]["contig_end"] == "1" and mc[0]["isolate_a"] == mc[0]["isolate_b"] == "0"
need(f"({mc[0]['letters_a']} against {mc[0]['letters_b']} letters)", "finding 7: Microcystis aeruginosa_C")
named = T(R + "page_named_genomes.tsv")
main_in = [r for r in named if r["in_replacement_beside_intact_y1"] == "1"]
need(f"Of the {len(named)} assemblies the page links, {len(main_in)} take part", "finding 7")
miss = [r["page_accession"] for r in named if r["in_replacement_beside_intact_y1"] == "0"]
need(f"({miss[0]} and {miss[1]})", "finding 7: the two not called")
assert all(r["beside_intact_y1_fixed_flanks"] == "1" for r in named)
assert all(r["beside_neither"] == r["beside_remnant"] == r["beside_motif_only"] == "0" for r in named)
need(f"| {len(main_in)} take part in a replacement beside intact Y1; all {len(named)} when the flanks are placed "
     f"the other way |", "page table: named assemblies")

# ---- 8. the species with neither
assert called["none"] == ["s__Hormoscilla sp014324065", "s__Microcoleus sp036705565", "s__Microcystis ichthyoblabe_A",
                          "s__Microcystis sp002282935", "s__Pseudanabaena sp020404895"]
no = [r for r in calls if r["y1_class"] == "none"]
assert all(r["second_copy"] == "0" for r in calls)
by_sp = defaultdict(list)
for r in no:
    by_sp[r["species"]].append(r)
ps = by_sp["s__Pseudanabaena sp020404895"]
letters = [int(r[k]) for r in ps for k in ("letters_a", "letters_b")]
ps_row = [r for r in cls["none"] if r["species"] == "s__Pseudanabaena sp020404895"][0]
need(f"| *Pseudanabaena sp020404895* | {min(letters)} to {max(letters)} | metagenome | {len(ps)} replaced haplotype "
     f"pairs, {len(ps_row['genomes_in_replacements'].split(','))} genomes", "finding 8: Pseudanabaena")
assert {r["signature_a"] for r in ps} == {"WVHYSNGLYGLSVQ"} == {r["signature_a"] for r in ia if "sp020404895" in r["species"]}
assert all(r["tail_a"] == r["tail_b"] == "1" and r["isolate_a"] == r["isolate_b"] == "0" for r in ps)
mco = by_sp["s__Microcoleus sp036705565"]
assert len(mco) == 1 and mco[0]["isolate_a"] == mco[0]["isolate_b"] == "1" and mco[0]["tail_a"] == "1"
need(f"| *Microcoleus sp036705565* | {mco[0]['letters_a']} and {mco[0]['letters_b']} | isolates | One replaced "
     f"haplotype pair, 3 genomes", "finding 8: Microcoleus")
ms = by_sp["s__Microcystis sp002282935"]
assert len(ms) == 5 and {r["start_after_signature"] for r in ms} == {"1419"} and {r["local_score"] for r in ms} == {"14"}
assert {tuple(sorted((r["letters_a"], r["letters_b"]))) for r in ms} == {("29", "35")}
need("| *Microcystis sp002282935* | 29 and 35 | metagenome | One haplotype (one genome) against five others. "
     "Lies 1,419 letters after the signature", "finding 8: Microcystis sp002282935")
mi = by_sp["s__Microcystis ichthyoblabe_A"]
assert len(mi) == 1 and mi[0]["letters_a"] == mi[0]["letters_b"] == "12" and mi[0]["edit_distance"] == "6"
assert mi[0]["isolate_a"] == mi[0]["isolate_b"] == "1"
ho = by_sp["s__Hormoscilla sp014324065"]
assert len(ho) == 1 and ho[0]["inversion_like"] == "1" and ho[0]["letters_a"] == ho[0]["letters_b"] == "16"
assert ho[0]["inverted_score"] == "16"
others = {s: sorted(cl for cl in ("intact", "cut", "remnant", "motif") if any(r["species"] == s for r in cls[cl]))
          for s in called["none"]}
assert others["s__Hormoscilla sp014324065"] == [] and others["s__Microcoleus sp036705565"] == ["motif"]
assert all("intact" in others[s] for s in called["none"] if "Microcystis" in s or "Pseudanabaena" in s)
overlap = {(r["class_a"], r["class_b"]): int(r["species_in_both"]) for r in T(R + "class_overlap.tsv")}
both = {r["species"] for r in cls["intact"]} & {r["species"] for r in cls["none"]}
assert len(both) == overlap[("intact", "none")]
need(f"{len(both)} of the {I[0]} species with an intact-Y1 locus also have loci with neither", "in short: overlap")

# ---- 9. variants
table = T(R + "species_table.tsv")
var = defaultdict(dict)
for r in table:
    var[r["variant"]][r["y1_class"]] = (int(r["species_with_replacement"]), int(r["species"]))
names = {
    "main": "**Main rule**", "min 20 letters": "At least 20 letters", "min 30 letters": "At least 30 letters",
    "unrelated: local score under 0.35 of length": "Unrelated: score under 0.35 of the length",
    "unrelated: local score under 0.65 of length": "Unrelated: score under 0.65 of the length",
    "flanks of 300 letters": "Flanks of 300 letters", "flanks with no difference": "Flanks with no difference",
    "flanks with up to 5 differences": "Flanks with up to 5 differences",
    "flanks fixed at signature and stop codon (not beside the stretch)": "Flanks fixed at the signature and the stop codon",
    "both flank rules at once": "Both flank placements at once",
    "an inserted or deleted run counts as one difference": "An inserted or deleted run counts as one difference",
    "Y1 profile cover at least 80": "Y1 match covers at least 80 of 121",
    "Y1 profile cover at least 110": "Y1 match covers at least 110 of 121",
    "Y1 within 300 letters": "Y1 within 300 letters", "Y1 within 1000 letters": "Y1 within 1,000 letters",
    "Y1 cut by contig end counted as intact": "Y1 cut by a contig end counted as intact",
    "remnant from 10 bits": "Remnant from 10 bits", "both loci in the same Y1 state": "Both loci in the same Y1 state",
    "motif with at most 1 mismatch": "Motif with at most 1 mismatch",
    "signature alone, no GUN4 profile": "Signature alone, no GUN4 profile",
    "no locus within 1,000/2,000 letters of a contig end": "No locus near a contig end (1,000 letters before, 2,000 after)",
    "no locus with a similar second copy in its own genome": "No locus with a similar second copy in its genome",
    "each species in one class only, the most complete": "Each species in one class only, the most complete",
    "species needs two different haplotypes": "Species needs two different haplotypes",
    "no genome from a metagenome or single cell": "Isolate genomes only",
    "stretches that look like an inversion not counted": "Inversion-like stretches not counted",
}
vsp = T(R + "variant_species.tsv")
ps_ = []
for v, name in names.items():
    d = var[v]
    for cl in ("intact", "remnant", "motif", "none", "none+tail"):
        assert d[cl][0] == sum(1 for r in vsp if r["variant"] == v and r["y1_class"] == cl), (v, cl)
    p = fisher(d["intact"][0], d["intact"][1] - d["intact"][0], d["none"][0], d["none"][1] - d["none"][0])
    ps_.append(p)
    need("| " + name + " | " + " | ".join(f"{d[cl][0]} of {d[cl][1]}" for cl in ("intact", "remnant", "motif", "none", "none+tail"))
         + f" | {fp(p)} |", f"finding 9: {v}")
    if v != "main":
        assert d["intact"][0] / d["intact"][1] > d["none"][0] / d["none"][1]
assert set(var) - set(names) == {"ends of other genes (base rate)"}
need(f"each of {len(names) - 1} other rule choices I tried (P from {fp(min(ps_[1:]))} to {fp(max(ps_[1:]))}", "in short: variants")
iso_v = var["no genome from a metagenome or single cell"]
need(f"the counts are {iso_v['intact'][0]} of {iso_v['intact'][1]} against {iso_v['none'][0]} of {iso_v['none'][1]} "
     f"(P = {fp(fisher(iso_v['intact'][0], iso_v['intact'][1] - iso_v['intact'][0], iso_v['none'][0], iso_v['none'][1] - iso_v['none'][0]))})",
     "in short: isolates")
dv = var["species needs two different haplotypes"]
need(f"the rows are {dv['intact'][0]} of {dv['intact'][1]} beside intact Y1 and {dv['none'][0]} of {dv['none'][1]} "
     f"with neither", "finding 6: identical copies")
m1v = var["motif with at most 1 mismatch"]["motif"]
need(f"{row('motif')[1]} of {row('motif')[0]} (at most two mismatches); {m1v[0]} of {m1v[1]} (at most one)", "page table: motif")


def vset(v, cl):
    return {r["species"] for r in vsp if r["variant"] == v and r["y1_class"] == cl}


main_i, main_n = vset("main", "intact"), vset("main", "none")
fixed = "flanks fixed at signature and stop codon (not beside the stretch)"
assert vset(fixed, "intact") - main_i == {"s__Capilliphycus robustus", "s__Pseudanabaena sp014696925", "s__Umezakia ovalisporum"}
assert vset("flanks of 300 letters", "intact") - main_i == {"s__Limnospira platensis", "s__Raphidiopsis raciborskii",
                                                              "s__Trichodesmium erythraeum"}
assert len(vset("flanks of 300 letters", "motif")) == 2 and not any(vset(v, "motif") for v in names if v != "flanks of 300 letters")
assert main_i - vset("min 30 letters", "intact") == {"s__JAAFJU01 sp025351345", "s__JBEAPM01 sp041164445"}
assert vset("min 30 letters", "none") == {"s__Pseudanabaena sp020404895", "s__Microcoleus sp036705565"}
assert vset("each species in one class only, the most complete", "none") == {"s__Hormoscilla sp014324065"}
assert "s__Microcystis aeruginosa_C" not in vset("no locus within 1,000/2,000 letters of a contig end", "intact")

# ---- 10. trial set against the rest
trial = {r["species"] for r in T(L + "small_set.tsv")}
need(f"The trial set holds {len(trial)} species", "finding 10")
need(f"The trial set is {len(T(L + 'small_set.tsv'))} genomes", "method: trial set")


def split(cl, inside):
    rows = [r for r in cls[cl] if (r["species"] in trial) == inside]
    return sum(int(r["replacement_locus_pairs"]) > 0 for r in rows), len(rows)


for inside, name in ((True, "Trial set (rules set here)"), (False, "All other species")):
    need("| " + name + " | " + " | ".join("%d of %d" % split(cl, inside) for cl in ("intact", "remnant", "motif", "none")) + " |",
         f"finding 10: {name}")
a, b = split("intact", False), split("none", False)
p_out = fisher(a[0], a[1] - a[0], b[0], b[1] - b[0])
need(f"Outside the trial set, {a[0]} of {a[1]} against {b[0]} of {b[1]} is no clear difference (P = {fp(p_out)})", "finding 10")
need(f"the counts are {a[0]} of {a[1]} beside intact Y1 against {b[0]} of {b[1]} with neither, which is no clear "
     f"difference (P = {fp(p_out)})", "in short: outside the trial set")

# ---- 11. ends of other genes
ctl = var["ends of other genes (base rate)"]["none"]
ctl_row = [r for r in table if r["variant"] == "ends of other genes (base rate)" and r["y1_class"] == "none"][0]
cc_ = T(R + "control_calls.tsv")
assert len({r["species"] for r in cc_}) == ctl[0] and len(cc_) == int(ctl_row["replacement_haplotype_pairs"])
need(f"**11. At the ends of other genes the same rule calls {ctl[0]} of {ctl[1]} species.**", "finding 11")
need(f"{c(cen['control gene ends (ends of other genes)'])} gene ends", "finding 11")
need(f"with {len(cc_)} replaced pairs of haplotypes among {c(int(ctl_row['haplotype_pairs']))}", "finding 11")
need(f"at the ends of other genes ({ctl[0]} of {ctl[1]} species)", "in short: base rate")
n_ps = sum(1 for r in calls if r["y1_class"] == "none" and r["species"] == "s__Pseudanabaena sp020404895")
need(f"{len(cc_)} of {c(int(ctl_row['haplotype_pairs']))} against {N[5]} of {c(N[4])} in the neither row, {n_ps} of which",
     "finding 11: per haplotype pair")

# ---- 12. planted control
draws = [{r["edit"]: r for r in T(R + f"control_planted_draw{d}.tsv")} for d in (1, 2, 3)]


def share(prefixes):
    vals = [float(d[e]["share_called"]) for d in draws for e in d if any(e.startswith(p) for p in prefixes)]
    assert vals
    return min(vals), max(vals)


def pct(lo, hi):
    lo_, hi_ = round(lo * 100), round(hi * 100)
    return f"{lo_} to {hi_}%"


assert all(int(d["replace 12 letters by 12 random"]["windows"]) == 400 for d in draws)
need(f"called in {pct(*share(['replace 12 letters']))} of windows at 12 letters, {pct(*share(['replace 15 letters']))} at 15",
     "finding 12")
assert share(["replace 20 letters", "replace 30 letters", "replace 50 letters by", "replace 100 letters"])[0] >= 0.99
zero = ["1% single", "5% single", "insertion of", "deletion of", "tandem duplication of", "run of 50 N",
        "replace 50 + 3 changes", "replace 50, sequence cut", "homopolymer"]
assert share(zero) == (0.0, 0.0)
assert share(["replace 50 + 2 changes"])[0] == 1.0
assert share(["inversion of 50"])[0] > 0.98
need(f"({pct(*share(['50 letters with 40%']))}; {pct(*share(['50 letters with 30%']))} at 30% changed; "
     f"{pct(*share(['50 letters with 20%']))} at 20%)", "finding 12")

# ---- 13. second program
for name, genomes, text in (("second_implementation_trial.tsv", "small_set.tsv", None),
                            ("second_implementation.tsv", "check_set.tsv", None)):
    s2 = {(r["table"], r["comparison"]): int(r["count"]) for r in T(R + name)}
    n_gen = len(T(L + genomes))
    assert s2[("loci", "only in the main scripts")] == s2[("loci", "only in the second program")] == 0
    assert all(v == 0 for k, v in s2.items() if k[1].startswith("different"))
    for cl in ("intact", "cut", "remnant", "motif", "none"):          # species counts of the two programs
        for what in ("with a comparable pair", "with a replacement"):
            assert s2[("species", f"{cl}: {what}, main scripts")] == s2[("species", f"{cl}: {what}, second program")]
    if name.endswith("trial.tsv"):
        assert s2[("pairs", "only in the main scripts")] == s2[("pairs", "only in the second program")] == 0
        need(f"On the {n_gen}-genome trial set the two programs give the same {c(s2[('loci', 'in both')])} gene ends",
             "finding 13: trial set")
        need(f"the same {c(s2[('pairs', 'in both')])} comparable pairs", "finding 13: trial set")
    else:
        only = s2[("pairs", "only in the main scripts")] + s2[("pairs", "only in the second program")]
        need(f"On a {n_gen}-genome check set", "finding 13")
        need(f"they agree on all {c(s2[('loci', 'in both')])} gene ends and on class and call for all "
             f"{c(s2[('pairs', 'in both')])} pairs both compare, {s2[('pairs', 'replacement in both')]} of them replacements",
             "finding 13")
        need(f"{only} more pairs are comparable in one program only", "finding 13")
        need(f"agrees on all {c(s2[('loci', 'in both')])} gene ends of a {n_gen}-genome check set and on the class and "
             f"call of all {c(s2[('pairs', 'in both')])} pairs both programs compare", "in short: second program")
check = T(L + "check_set.tsv")
need(f"(all {len({r['species'] for r in check if r['why'] == 'replacement called'})} species with a call, and "
     f"{len({r['species'] for r in check if r['why'] == 'drawn'})} species drawn with a fixed seed)", "finding 13")

# ---- 14. duplications, from the row-level table
dup = T(R + "duplications.tsv")
exact = [r for r in dup if r["exact"] == "1"]
need(f"There are {len(exact)} of these in {c(len(dup))} duplications of any kind", "finding 14")


def py(rows, pos="-2"):
    return sum(1 for r in rows if r[f"y1_strand_{pos}"] in "CT")


ge = [r for r in exact if r["zone"] == "gene end"]
el = [r for r in exact if r["zone"] != "gene end"]
rows14 = [("Gene end (signature to stop codon)", ge), ("Elsewhere in the compared stretch", el),
          ("Gene end, 3 letters or more", [r for r in ge if int(r["length"]) >= 3]),
          ("Elsewhere, 3 letters or more", [r for r in el if int(r["length"]) >= 3]),
          ("Gene end, pair beside intact Y1", [r for r in ge if r["y1_class"] == "intact"]),
          ("Gene end, pair with no Y1 and no motif", [r for r in ge if r["y1_class"] == "none"])]
for name, rows in rows14:
    need(f"| {name} | {len(rows)} | {py(rows)} |", f"finding 14: {name}")
need(f"**14. Tandem duplications at the gene end: {py(ge)} of {len(ge)} have a pyrimidine", "finding 14")
p_dup = fisher(py(ge), len(ge) - py(ge), py(el), len(el) - py(el))
need(f"Fisher's exact test for {py(ge)} of {len(ge)} against {py(el)} of {len(el)} gives P = {fp(p_dup)}", "finding 14")
need(f"The {len(ge)} come from {len({r['species'] for r in ge})} species in "
     f"{len({r['species'][3:].split()[0] for r in ge})} genera", "finding 14")
others_ = {pos: py(ge, pos) for pos in ("-4", "-3", "-1", "+1", "+2", "+3", "+4")}
assert max(others_.values()) == others_["+2"] < py(ge)
need(f"but +2 is close ({others_['+2']} of {len(ge)})", "finding 14")
bg = {r["background_pyrimidine_share"] for r in T(R + "duplication_summary.tsv")}
assert len(bg) == 1
need(f"over all compared sequence is {float(bg.pop()) * 100:.1f}%", "finding 14")
ny, iy = rows14[5][1], rows14[4][1]
need(f"({py(ny)} of {len(ny)})", "in short: duplications without Y1")
need(f"{py(ge)} of {len(ge)} exact tandem duplications at the gene end have a pyrimidine (the letter C or T) two "
     f"letters before the junction (the place where the two copies meet), against {py(el)} of {len(el)} elsewhere",
     "in short: duplications")
need(f"| {py(ge)} of {len(ge)} at the gene end; {py(el)} of {len(el)} elsewhere |", "page table: duplications")
need(f"| {py(ny)} of {len(ny)}; {py(iy)} of {len(iy)} |", "page table: duplications by Y1")

# ---- the page's own numbers, where the saved page is at hand
page_quotes = ["6,343 cyanobacterial", "27,622 GUN4-type gene ends", "8 of 48 species", "1 of 560 species",
               "3 of 560 species", "0 of 114 species", "(46 species)", "(130 species", "7.2 × 10⁻⁹", "1.2 × 10⁻⁷",
               "3.8 × 10⁻⁵", "29 of 4,778 motif copies", "28 of 33", "9 of 24", "10 of 11 duplications",
               "3 of 4 beside intact Y1", "117 pairs of haplotype sequences beside Y1 and 8,061 without",
               "784 newer assemblies", "0 of 51", "8 of 41", "31 of 32", "71% of 2,407", "53%", "25 distinct segments",
               "carried 84", "3 of 621 molecules", "5,312 of the assemblies", "883 NCBI assemblies",
               "5,590 IMG/M metagenome assemblies", "about 2,800 ENA", "4,000 Sequence Read Archive runs",
               "414 segments", "500 CRISPR spacers", "143 Gb", "excluded on inspection",
               "at least 12 unrelated nucleotides between 600-nt flanks that each had at most two differences",
               "conserved sequence that follows variable segments", "17 genera"]
page_note = "page text not at hand (data/page/page.txt): the page's own numbers were not re-checked"
if os.path.exists("data/page/page.txt"):
    page = norm(open("data/page/page.txt", encoding="utf-8").read())
    missing = [q for q in page_quotes if norm(q) not in page]
    page_note = f"page numbers quoted in the README found on the saved page: {len(page_quotes) - len(missing)} of {len(page_quotes)}"
    for q in missing:
        checks.append((q, "page quote", False))

bad = [(t, w) for t, w, ok_ in checks if not ok_]
for t, w in bad:
    print(f"NOT IN README ({w}): {t}")
print(f"{len(checks) - len(bad)} of {len(checks)} checks pass")
print(page_note)
sys.exit(1 if bad else 0)
