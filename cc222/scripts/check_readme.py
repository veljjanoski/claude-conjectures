"""Check the README's numbers against the result tables.

Each number is recomputed here from the per-call and per-read tables in
results/ (not from the summary tables where a raw table exists), written the
way the README writes it, and looked for in the README's text. Anything not
found is reported.

Usage, from the cc222 folder:
    python -I scripts/check_readme.py
"""
import csv
import re
import sys
from collections import Counter
from pathlib import Path

R = "results/"


def T(name):
    with open(R + name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


readme = open("README.md", encoding="utf-8").read().replace("\u2212", "-")
readme = re.sub(r"\s+", " ", readme)
checks = []


def need(text, why):
    checks.append((text, why, text in readme))


def c(n):
    return f"{n:,}"


def fb(r):
    return r["frame"] in ("shift", "stop")


def inside(r):
    """The hairpin fits in one placement of the extra DNA (3 letters of slack at each end)."""
    x0, x1 = (int(x) for x in r["edge_range"].split("-"))
    hs, he, k = int(r["window_hairpin_start"]), int(r["window_hairpin_end"]), int(r["dna_insert"])
    return any(x - 3 <= hs and he <= x + k - 1 + 3 for x in range(x0, x1 + 1))


def tally(rows):
    """inserts, genomes, frame-breaking inserts, genomes with one"""
    f = [r for r in rows if fb(r)]
    return len(rows), len({r["genome"] for r in rows}), len(f), len({r["genome"] for r in f})


# ---------------------------------------------------------------- findings 1-3
g = T("loci_gtdb.tsv")
n = T("loci_newer.tsv")
survey = {r["set"]: r for r in T("survey.tsv")}
a = tally(g)
rp = tally([r for r in g if r["is_rep"] == "1"])
n_all = int(survey["GTDB SAR11, all genomes"]["genomes"])
n_rep = int(survey["GTDB SAR11, species representatives"]["genomes"])
need(f"| Representative genomes searched | 1,251 of 1,303 | {c(n_rep)} |", "representatives searched")
need(f"| Inserts | at least 55 (53 distinct) | {rp[0]} ({rp[2]} break the frame) |", "rep inserts")
need(f"| Genomes with an insert | 48 (3.8%) | {rp[1]} ({100 * rp[1] / n_rep:.1f}%); {rp[3]} with a frame-breaking one |",
     "rep genomes")
need(f"{a[0]} inserts in {a[1]} of {c(n_all)} genomes ({a[2]} in {a[3]} break the frame)", "all GTDB")

pl = T("page_listed_genomes.tsv")
called = [r for r in pl if int(r["inserts"]) > 0]
car = [r for r in pl if r["page_role"] == "insert_carrier"]
need(f"{len(called)} of the page's {len(pl)} listed genomes are called", "page-listed called")
need(f"calls an insert in {sum(int(r['inserts']) > 0 for r in car)} of the {len(car)}", "carriers called")
two = [r for r in g if r["genome"] == "GCA_902556825.1"]
need(f"both inserts ({' and '.join(sorted(r['insert'] for r in two))} letters)", "two-insert genome")
need(f"The {len(pl) - len(called)} that are not called", "not called")
unl = [r for r in g if r["is_rep"] == "1" and r["page_named"] != "1"]
need(f"calls {len({r['genome'] for r in unl})} representatives that the page does not list, "
     f"{len({r['genome'] for r in unl if fb(r)})} of them frame-breaking", "unlisted reps")

lens = sorted(int(r["insert"]) for r in g if fb(r))
need(f"One frame-breaking insert has {lens[0]} letters, the other {len(lens) - 1} have "
     f"{lens[1]}\u2013{lens[-1]}", "lengths")
fr = Counter(r["frame"] for r in g)
need(f"Of {len(g)} inserts, {fr['shift']} shift the frame, {fr['stop']} keep it but hold a stop codon, "
     f"and {fr['open']} are open", "frames")
stems = [int(r["stem"]) for r in g if fb(r)]
need(f"Stems have {min(stems)}\u2013{max(stems)} pairs", "stems")
genes_fb = sorted({r["gene"] for r in g if fb(r)})
need(f"The {a[2]} frame-breaking inserts are in {len(genes_fb)} genes", "genes")
assert all(413 <= int(x[1:]) <= 510 for x in genes_fb), "a frame-breaking GTDB insert outside genes 413-510"
ref = {r["gene"]: r for r in T("genes.tsv")}
span = int(ref["g0510"]["end"]) - int(ref["g0413"]["start"]) + 1
need(f"{c(round(span, -3))} of its 1.3 million letters, {510 - 413 + 1} of its 1,352 genes", "stretch")
for gene, label in (("g0500", "g0500, GcrA family cell cycle regulator"),
                    ("g0475", "g0475, translation initiation factor IF-1 (*infA*)"),
                    ("g0458", "g0458, histone deacetylase family protein"),
                    ("g0492", "g0492, S1 RNA-binding domain protein (probably the page's *rpsA*)"),
                    ("g0483", "g0483, exonuclease domain protein"),
                    ("g0484", "g0484, thioredoxin family protein"),
                    ("g0413", "g0413, TlpA family protein disulfide reductase"),
                    ("g0482", "g0482, hypothetical protein"),
                    ("g0446", "g0446, cobaltochelatase CobT-related protein"),
                    ("g0510", "g0510, malate synthase G"),
                    ("g0454", "g0454, peptide deformylase")):
    row = (sum(r["gene"] == gene and fb(r) for r in g),
           sum(r["gene"] == gene and fb(r) and r["is_rep"] == "1" for r in g),
           sum(r["gene"] == gene and fb(r) for r in n))
    need(f"| {label} | {row[0]} | {row[1]} | {row[2]} |", "gene row " + gene)
out = [r for r in n if fb(r) and not 413 <= int(r["gene"][1:]) <= 510]
assert {r["gene"] for r in out} == {"g0824", "g1286"}
need(f"| g0824 and g1286 (outside the stretch) | 0 | 0 | {len(out)} |", "genes outside")

# ---------------------------------------------------------------- finding 6
pc = {r["group"].strip(): r for r in T("control_planted.tsv")}
h = pc["in a gene with a counterpart"]
need(f"| In a gene with a counterpart | {h['planted']} | {h['found']} "
     f"({100 * int(h['found']) / int(h['planted']):.0f}%) | {h['found_with_right_length']} |", "planted main")
need(f"| In a gene without a counterpart | {pc['in a gene without a counterpart']['planted']} | "
     f"{pc['in a gene without a counterpart']['found']} |", "planted no counterpart")
need(f"| Between genes | {pc['between genes']['planted']} | {pc['between genes']['found']} |", "planted between")
need(f"| Calls where nothing was planted | \u2014 | {pc['calls at places where nothing was planted']['found']} |",
     "planted invented")
d = [pc[f"nearer gene end {k} amino acids away"] for k in ("0-9", "10-19", "20-39", "40-99", "100 or more")]
need(f"{d[0]['found']} of {d[0]['planted']} found when the insert is under 10 amino acids", "planted 0-9")
need(f"{d[1]['found']} of {d[1]['planted']} at 10\u201319, {d[2]['found']} of {d[2]['planted']} at 20\u201339, "
     f"{d[3]['found']} of {d[3]['planted']} at 40\u201399, and {d[4]['found']} of {d[4]['planted']} further in",
     "planted by distance")
lo = [pc[f"whole gene scores {k}"] for k in ("0-50 bits", "50-100 bits")]
hi = pc["whole gene scores 200 bits or more"]
need(f"{sum(int(x['found']) for x in lo)} of {sum(int(x['planted']) for x in lo)} found when the whole gene "
     f"scores under 100 bits", "planted weak genes")
need(f"{hi['found']} of {hi['planted']} when it scores 200 or more", "planted strong genes")

# ---------------------------------------------------------------- finding 10
iso = survey["GTDB SAR11, cultured (NCBI source: isolate)"]
need(f"| Cultured GTDB strains with an insert | 0 of 66 | {iso['genomes_with_insert']} of {iso['genomes']} genomes",
     "cultured")
proj = Counter(r["bioproject"] for r in g if fb(r))
top = next(k for k in survey if k.startswith("GTDB SAR11, project "))
pname = top.split()[-1]
inproj = len({r["genome"] for r in g if fb(r) and r["bioproject"] == pname})
need(f"| Carriers from the one single-cell project | 75 of 79, among 2,208 genomes | {inproj} of {a[3]}, among "
     f"{c(n_all)} genomes |", "project carriers")
np_ = int(survey[top]["genomes"])
need(f"The project is {pname}", "project name")
need(f"{c(np_)} of the {c(n_all)} GTDB SAR11 genomes: {inproj} of them ({100 * inproj / np_:.1f}%) carry a "
     f"frame-breaking insert, against {a[3] - inproj} of the other {n_all - np_} "
     f"({100 * (a[3] - inproj) / (n_all - np_):.1f}%)", "project rates")
pel = survey["GTDB SAR11, genus Pelagibacter"]
assert int(pel["genomes_with_frame_breaking_insert"]) == a[3]
need(f"All {a[3]} carriers are in the genus", "genus")
ce = {r["set"]: r for r in T("contig_ends.tsv")}
assert int(ce["GTDB"]["hairpin_within_100_letters_of_a_contig_end"]) == \
    sum(fb(r) and int(r["to_contig_end"]) < 100 for r in g) == 0
need(f"none of {a[2]} within 100 letters of an end, {sum(fb(r) and int(r['to_contig_end']) < 600 for r in g)} "
     f"within 600", "contig ends gtdb")
need(f"median {ce['GTDB']['median_contigs_carrier_genomes']} contigs against "
     f"{ce['GTDB']['median_contigs_other_genomes']}", "contigs")

# ---------------------------------------------------------------- finding 11
b = tally(n)
n_new = int(survey["Newer NCBI genomes, all"]["genomes"])
need(f"{c(n_new)} SAR11 assemblies", "newer total")
need(f"| Newer genomes with an insert | 138 of 8,644 (1.6%) | {b[3]} of {c(n_new)} ({100 * b[3] / n_new:.1f}%) "
     f"with a frame-breaking one; {b[1]} ({100 * b[1] / n_new:.1f}%) with any call |", "newer carriers")
need(f"{b[3]} of {c(n_new)} ({100 * b[3] / n_new:.1f}%) have an insert", "in short: newer, frame-breaking")
need(f"and {b[1]} ({100 * b[1] / n_new:.1f}%) have any call", "in short: newer, any call")
need(f"| Projects they come from | at least 12 | {len({r['bioproject'] for r in n if fb(r)})} (frame-breaking); "
     f"{len({r['bioproject'] for r in n})} (any call) |", "newer projects")
src = Counter()
for acc, s in {(r["genome"], r["ncbi_source"]) for r in n if fb(r)}:
    src[s] += 1
need(f"Of the {b[3]}, {src['metagenome']} are genomes assembled from metagenomes, {src['single cell']} are "
     f"single-cell genomes and {src['isolate']} is labelled as an isolate", "newer sources")
ntests = len(re.findall(r"^    def test_", open("scripts/test_cc222.py", encoding="utf-8").read(), flags=re.M))
need(f"{ntests} unit tests", "number of tests")
miss_far = int(d[4]["planted"]) - int(d[4]["found"])
need(f"{miss_far} of the {int(h['planted']) - int(h['found'])} are 100 or more amino acids from a gene end",
     "planted: misses far from ends")
np2 = {r["bioproject"]: r for r in T("newer_projects.tsv")}
k3 = [(len({r["genome"] for r in n if fb(r) and r["bioproject"] == p}), c(int(np2[p]["genomes_scanned"])), p)
      for p in ("PRJNA1259050", "PRJEB103743", "PRJEB72907")]
assert [x[2] for x in k3] == [r["bioproject"] for r in T("newer_projects.tsv")[:3]]     # the three largest
need(f"{k3[0][0]} of {k3[0][1]} genomes of {k3[0][2]}, {k3[1][0]} of {k3[1][1]} of {k3[1][2]} and "
     f"{k3[2][0]} of {k3[2][1]} of {k3[2][2]}", "newer projects")
inreg = sum(fb(r) and 413 <= int(r["gene"][1:]) <= 510 for r in n)
need(f"{inreg} of the {b[2]} frame-breaking inserts are in the same stretch", "newer in stretch")
need(f"The {b[2] - inreg} others (genes g0824 and g1286)", "newer outside")
need(f"{sum(int(r['to_contig_end']) < 600 for r in out)} of them lie within 600 letters", "outside at ends")
need(f"{sum(fb(r) and int(r['to_contig_end']) < 600 for r in n)} of the {b[2]} lie within 600 letters of a "
     f"contig end ({sum(fb(r) and int(r['to_contig_end']) < 100 for r in n)} within 100)", "newer contig ends")
op = [r for r in n if not fb(r)]
og = Counter(r["gene"] for r in op).most_common(2)
need(f"The {len(op)} calls that do not break the frame are mostly two genes ({og[0][1]} in an ammonium "
     f"transporter, {og[1][1]} in a hypothetical protein)", "newer open")
inf = [r for r in n if r["gene"] == "g0475"]
assert {r["insert"] for r in inf} == {"54", "48"} and {r["frame"] for r in inf} == {"stop"}
need(f"All {len(inf)} *infA* inserts in the newer genomes have 54 or 48 letters", "newer infA")
ig = [r for r in g if r["gene"] == "g0475"]
need(f"In GTDB, {sum(r['frame'] == 'shift' for r in ig)} of {len(ig)} shift the frame", "gtdb infA frames")
sg = {r["gene"]: r for r in T("split_genes_GE-M12.tsv")}
t13 = "g0413 g0446 g0454 g0458 g0475 g0482 g0483 g0484 g0492 g0500 g0510 g0824 g1286".split()
assert not any(sg[x]["splits"] for x in t13)
whole = sum(bool(sg[x]["best_bits"]) and int(sg[x]["best_hit_to"]) - int(sg[x]["best_hit_from"]) + 1
            >= 0.85 * int(sg[x]["amino_acids"]) for x in t13)
none = sum(not sg[x]["best_bits"] for x in t13)
need(f"split gene among the {len(t13)} genes of the table above: {whole} match in one piece", "GE-M12 whole")
need(f"{len(t13) - whole - none} match only in part and {none} not at all", "GE-M12 rest")

# ---------------------------------------------------------------- finding 12
co = {r["group"]: r for r in T("control_outside.tsv")}
sp = survey[top]
need(f"| SAR11 genomes of the same project | {c(int(sp['genomes']))} | \u2014 | {sp['inserts']} | "
     f"{sp['frame_breaking_inserts']} |", "outside: SAR11 row")
for grp, label in (("HIMB59", "Order HIMB59 (once counted as SAR11)"), ("Prochlorococcus", "*Prochlorococcus*")):
    r = co[grp]
    need(f"| {label} | {r['genomes']} | {c(int(r['hairpins']))} | {r['inserts']} | {r['frame_breaking_inserts']} |",
         "outside " + grp)

# ---------------------------------------------------------------- finding 13
si = {r["quantity"]: r["value"] for r in T("second_implementation.tsv")}
assert si["inserts, main code"] == si["inserts, second code"] == si["same hairpin in both"] == str(len(g))
k = si["of them same gene, insert length, stem, G-C pairs and frame label"]
need(f"calls the same {len(g)} inserts", "second: same calls")
need(f"frame label in {k} of {len(g)}", "second: same labels")

# ---------------------------------------------------------------- findings 14-16
rd = T("reads_each.tsv")


def close(r, mm=1, flank=30):
    return (int(r["left_len"]) >= flank and int(r["right_len"]) >= flank and int(r["mm_left"]) <= mm
            and int(r["mm_right"]) <= mm and int(r["mm_insert"]) <= 3)


def kr(rows):
    return sum(r["kind"] == "retained" for r in rows), sum(r["kind"] == "removed" for r in rows)


shown_loci = {r["locus"] for r in T("dna_check_each.tsv")
              if r["dna_insert"] and 38 <= int(r["dna_insert"]) <= 60 and inside(r)}


def counted(r):
    """A locus with an insert: a call of the main search, or a hairpin where finding 8 shows one."""
    return r["class"] == "main" or r["locus"] in shown_loci


rna = [r for r in rd if r["role"] == "rna" and close(r) and counted(r)]
dna = [r for r in rd if r["role"] == "dna" and close(r) and counted(r)]
runs = T("reads_by_run.tsv")
log = T("../data/_listing/stream_log.tsv")
assert all(r["md5_ok"] == "1" for r in log)
need(f"all {sum(r['library'] == 'rna' for r in runs)} RNA runs of study SRP562826 and "
     f"{sum(r['library'] == 'dna' for r in runs)} DNA runs", "runs")
need(f"{sum(int(r['bytes']) for r in log) / 1e9:.0f} GB in {len(log)} files", "bytes streamed")
k, m = kr(rna)
sense = sum((r["file"], r["read_direction"]) in (("1", "antisense"), ("2", "sense")) for r in rna)
need(f"| RNA reads that keep the insert | 326 of 328 in 105 runs (99.4%) | {k} of {k + m} in the "
     f"{len({r['run'] for r in rna})} runs |", "rna retained")
need(f"{k} ({sense} in the sense direction)", "rna sense")
need(f"| Loci with reads | about 35 | {len({r['locus'] for r in rna})} |", "rna loci")
kd, md = kr(dna)
need(f"{kd} of {kd + md}, at {len({r['locus'] for r in dna})} loci ({sum(r['gene'] == 'g0475' for r in dna)} at "
     f"*infA*)", "dna retained")
need(f"the {sum(r['library'] == 'dna' for r in runs)} DNA runs hold only {kd + md} reads at these loci",
     "dna baseline")
need(f"The {k} reads are {len({(r['run'], r['read']) for r in rna})} read pairs", "read pairs")
need(f"{sum(r['class'] == 'main' for r in rna)} are at calls of the main search and "
     f"{sum(r['class'] != 'main' for r in rna)} at the further loci", "rna classes")
bg = Counter(r["gene"] for r in rna)
need(f"thioredoxin-like {bg['g0484']}, GcrA {bg['g0500']}, *infA* {bg['g0475']}, S1 {bg['g0492']}, histone "
     f"deacetylase family {bg['g0458']}, exonuclease domain {bg['g0483']}, TlpA family {bg['g0413']}", "rna genes")
assert sum(bg.values()) == sum(bg[x] for x in ("g0484", "g0500", "g0475", "g0492", "g0458", "g0483", "g0413"))
assert bg["g0484"] > sum(bg.values()) / 2
need(f"has {bg['g0475']} reads", "rna infA")
other = [r for r in rd if r["role"] == "rna" and close(r) and not counted(r)]
assert all(r["kind"] == "retained" for r in other)
need(f"Not counted: {len(other)} more RNA reads", "rna reads elsewhere")
v = {}
for label, mm, flank in (("0", 0, 30), ("2", 2, 30), ("3", 3, 30), ("f24", 1, 24), ("f40", 1, 40)):
    v[label] = (kr([r for r in rd if r["role"] == "rna" and close(r, mm, flank) and counted(r)]),
                kr([r for r in rd if r["role"] == "dna" and close(r, mm, flank) and counted(r)]))
need(f"With no mismatch allowed: {v['0'][0][0]} kept, {v['0'][0][1]} without the insert", "no mismatch")
need(f"With up to 2 per side: {v['2'][0][0]} and {v['2'][0][1]} "
     f"({100 * v['2'][0][0] / sum(v['2'][0]):.1f}%)", "2 mismatches")
need(f"Up to 3: {v['3'][0][0]} and {v['3'][0][1]} ({100 * v['3'][0][0] / sum(v['3'][0]):.1f}%)", "3 mismatches")
need(f"With 24 letters per side instead of 30: {v['f24'][0][0]} and {v['f24'][0][1]}. With 40: "
     f"{v['f40'][0][0]} and {v['f40'][0][1]}", "flank lengths")
need(f"In DNA: {v['2'][1][0]} and {v['2'][1][1]} with up to 2 mismatches, {v['3'][1][0]} and {v['3'][1][1]} "
     f"with up to 3", "dna looser")
rs = {(r["rule"], r["library"], r["loci"]): r for r in T("reads_summary.tsv")}
m1_ = rs[("main: 30 letters each side, at most 1 mismatch per side", "rna", "counted")]
assert (int(m1_["retained"]), int(m1_["removed"])) == (k, m)
need(f"the looser rules give {rs[('at most 2 mismatches per side', 'rna', 'counted')]['percent_retained_corrected']}% "
     f"and {rs[('at most 3 mismatches per side', 'rna', 'counted')]['percent_retained_corrected']}%", "corrected")
sc = {r["library"]: r for r in T("splicing_control.tsv")}["rna"]
need(f"{sc['introns_seen']} introns have reads: {c(int(sc['spliced_reads']))} reads across a spliced junction, "
     f"and {sc['unspliced_reads_5_end']} and {sc['unspliced_reads_3_end']} across the two ends", "splicing counts")
need(f"({sc['percent_unspliced']}% unspliced", "splicing percent")
need(f"Of the {sc['introns_with_10_reads']} introns with 10 or more reads, {sc['of_them_mostly_spliced']} are "
     f"mostly spliced", "introns mostly spliced")
ss = T("splicing_strand.tsv")
right = sum(int(r["spliced_reads"]) for r in ss if (r["read_file"], r["direction_relative_to_gene"])
            in (("1", "antisense"), ("2", "sense")))
tot = sum(int(r["spliced_reads"]) for r in ss)
need(f"Of the {k} insert reads, {sense} ({100 * sense / k:.1f}%)", "strand of insert reads")
need(f"{c(right)} of {c(tot)} ({100 * right / tot:.1f}%)", "strand of spliced reads")
scd = {r["library"]: r for r in T("splicing_control.tsv")}["dna"]
need(f"{scd['spliced_reads']} reads across a spliced junction and "
     f"{int(scd['unspliced_reads_5_end']) + int(scd['unspliced_reads_3_end'])} across unspliced ones",
     "dna runs, splicing")

# ---------------------------------------------------------------- findings 4, 5, 7
rp_ = {r["positions"]: r for r in T("control_random_places.tsv")}
real = rp_["real hairpins"]
assert int(real["inserts"]) == len(g) and int(real["frame_breaking"]) == a[2]
inreg_g = sum(413 <= int(r["gene"][1:]) <= 510 for r in g)
need(f"| The real hairpins | {len(g)} | {a[2]} | {inreg_g} |", "random: real row")
draws = [rp_[f"random places, draw {i}"] for i in (1, 2, 3)]
for i, dr in enumerate(draws, 1):
    need(f"| Random places, draw {i} | {dr['inserts']} | {dr['frame_breaking']} | {dr['in_region_g0413_g0510']} |",
         f"random draw {i}")
tot = sum(int(dr["inserts"]) for dr in draws)
tfb = sum(int(dr["frame_breaking"]) for dr in draws)
need(f"{min(int(dr['inserts']) for dr in draws)}\u2013{max(int(dr['inserts']) for dr in draws)} times per draw",
     "random range")
need(f"{tot - tfb} of those {tot} calls are open", "random open")
words = {1: "one", 0: "none", 2: "two"}
need(f"Only {tfb} break the frame, and {words[sum(int(dr['frame_breaking_in_region']) for dr in draws)]} of the "
     f"{tfb} is in the stretch", "random frame-breaking")
need(f"The {len(g) - a[2]} open calls at real hairpins, and the {len(op)} open ones in the newer genomes",
     "open calls")
VAR = {
    "main": "Main rule",
    "stem >= 10": "Stem of at least 10 pairs (main: 9)",
    "stem >= 11": "Stem of at least 11",
    "stem >= 12": "Stem of at least 12",
    "G-C pairs >= 60% of stem": "G-C pairs at least 60% of the stem (main: 50%)",
    "G-C pairs >= 70% of stem": "G-C pairs at least 70%",
    "every reported hit (about 17 bits and up)": "Any reported match, about 17 bits and up (main: 20)",
    "bits >= 30": "Both matches at least 30 bits",
    "bits >= 40": "Both matches at least 40 bits",
    "insert 42-54": "Insert of 42\u201354 letters (main: 38\u201360)",
    "insert 30-60": "Insert of 30\u201360 letters",
    "insert 20-60": "Insert of 20\u201360 letters",
    "hits within 5 amino acids": "Matches at most 5 amino acids apart in the protein (main: 10)",
    "hits within 20 amino acids": "Matches at most 20 apart",
    "hits anywhere in the flanks": "Matches anywhere in the 600 letters, not only next to the hairpin",
    "hits anywhere, bits >= 30": "Anywhere, both at least 30 bits",
    "hits anywhere, bits >= 40": "Anywhere, both at least 40 bits",
}
var = T("variants.tsv")
assert len(var) == len(VAR)
for r in var:
    need(f"| {VAR[r['variant']]} | {r['gtdb_inserts']} in {r['gtdb_genomes']} | {r['gtdb_rep_inserts']} in "
         f"{r['gtdb_rep_genomes']} | {r['newer_inserts']} in {r['newer_genomes']} | {r['control1_inserts']}, "
         f"{r['control2_inserts']}, {r['control3_inserts']} |", "variant: " + r["variant"])
vm = {r["variant"]: r for r in var}
assert (int(vm["main"]["gtdb_inserts"]), int(vm["main"]["gtdb_rep_inserts"]), int(vm["main"]["newer_inserts"])) \
    == (len(g), rp[0], len(n))
cr = lambda k: sorted(int(vm[k][f"control{i}_inserts"]) for i in (1, 2, 3))     # noqa: E731
need(f"places give more calls ({cr('insert 20-60')[0]}\u2013{cr('insert 20-60')[2]}) than the real hairpins "
     f"({vm['insert 20-60']['gtdb_inserts']})", "looser rules: short inserts")
k_any, k_30 = "hits anywhere in the flanks", "hits anywhere, bits >= 30"
k_40 = "hits anywhere, bits >= 40"
need(f"({cr(k_any)[0]}\u2013{cr(k_any)[2]} against {vm[k_any]['gtdb_inserts']})", "looser rules: anywhere")
need(f"({cr(k_30)[0]}\u2013{cr(k_30)[2]} against {vm[k_30]['gtdb_inserts']})", "looser rules: anywhere, 30 bits")
need(f"({cr(k_40)[0]}\u2013{cr(k_40)[2]} against {vm[k_40]['gtdb_inserts']})", "looser rules: anywhere, 40 bits")
gc60 = vm["G-C pairs >= 60% of stem"]
need(f"At 60% the representatives have {gc60['gtdb_rep_inserts']} inserts in {gc60['gtdb_rep_genomes']} genomes",
     "G-C cut 60%")
rep_vals = sorted(int(r["gtdb_rep_inserts"]) for r in var)
assert not [x for x in rep_vals if 75 <= x <= 105]
assert rep_vals[-1] == int(vm[k_any]["gtdb_rep_inserts"]) and rep_vals[-2] == int(vm[k_30]["gtdb_rep_inserts"])
need(f"the values go up to {rep_vals[-2]} and then jump to {rep_vals[-1]}", "looser rules, representatives")
gc = T("control_no_gc_filter.tsv")
sub = T("../data/_listing/at_subset.tsv")
with_call = {r["genome"] for r in g}
need(f"In {len(sub)} genomes (the {sum(r['accession'] in with_call for r in sub)} with a call and "
     f"{sum(r['accession'] not in with_call for r in sub)} others drawn at random)", "no-filter genomes")
assert gc[0]["inserts"] == gc[1]["inserts"] and gc[0]["frame_breaking"] == gc[1]["frame_breaking"]
need(f"| G-C pairs at least half of the stem | {c(int(gc[1]['number']))} | {gc[1]['inserts']} | "
     f"{gc[1]['frame_breaking']} | {gc[1]['in_region_g0413_g0510']} |", "no-filter: G-C-rich")
need(f"| G-C pairs under half | {c(int(gc[2]['number']))} | {gc[2]['inserts']} | {gc[2]['frame_breaking']} | "
     f"{gc[2]['in_region_g0413_g0510']} |", "no-filter: A-T-rich")
assert gc[2]["open"] == gc[2]["inserts"]
need(f"The {gc[2]['inserts']} calls at A-T-rich hairpins are all open", "no-filter: open")

# ---------------------------------------------------------------- finding 8
dn = T("dna_check_each.tsv")
frame_of = {(r["genome"], r["gene"], r["insert"]): r["frame"] for r in g + n}
all_calls = {"G": g, "N": n}


def is_fb(r):
    return frame_of[(r["genome"], r["gene"], r["protein_insert"])] in ("shift", "stop")


cells = []
for L in "GN":
    m = [r for r in dn if r["locus"][0] == L and r["class"] == "main"]
    assert len(m) == len(all_calls[L])
    f = [r for r in m if is_fb(r)]
    sh = [r for r in f if r["dna_insert"]]
    same = [r for r in sh if r["dna_insert"] == r["protein_insert"]]
    ins = [r for r in same if inside(r)]
    o = [r for r in m if not is_fb(r)]
    cells.append((len(f), len(sh), len(same), len(ins), sum(bool(r["dna_insert"]) for r in o), len(o),
                  min(int(r["dna_insert"]) for r in ins), max(int(r["dna_insert"]) for r in ins)))
G_, N_ = cells
need(f"| Frame-breaking calls of the main search | {G_[0]} | {N_[0]} |", "dna: calls")
need(f"| Of them, some other genome has the gene without the insert | {G_[1]} | {N_[1]} |", "dna: shorter")
need(f"| Of them, missing letters = the length estimated from the protein | {G_[2]} | {N_[2]} |", "dna: same")
need(f"| Of them, hairpin inside the missing letters | {G_[3]} | {N_[3]} |", "dna: hairpin inside")
need(f"| Open calls with such a shorter version elsewhere | {G_[4]} of {G_[5]} | {N_[4]} of {N_[5]} |", "dna: open")
assert (G_[6], G_[7]) == (N_[6], N_[7])
need(f"The inserts are {G_[6]}\u2013{G_[7]} letters at the DNA level too", "dna: lengths")
nos = [r for r in dn if r["locus"][0] == "G" and r["class"] == "main" and is_fb(r) and not r["dna_insert"]]
need(f"For the other {len(nos)} GTDB calls ({sum(r['gene'] == 'g0500' for r in nos)} in GcrA)", "dna: none found")
need(f"all {c(n_all + n_new)} genomes", "genomes compared")
shown = [r for r in dn if r["locus"][0] == "G" and r["dna_insert"] and inside(r)]
s38 = [r for r in shown if 38 <= int(r["dna_insert"]) <= 60]
more_ = [r for r in s38 if r["class"] != "main"]
tx = [int(r["dna_insert"]) for r in more_ if r["gene"] == "g0484"]
s1 = sorted({int(r["dna_insert"]) for r in more_ if r["gene"] == "g0492"})
assert len(tx) + sum(r["gene"] == "g0492" for r in more_) == len(more_) and len(s1) == 2
need(f"{len(more_)} more inserts of 38\u201360 letters with the hairpin inside: {len(tx)} in the thioredoxin-like "
     f"gene ({min(tx)}\u2013{max(tx)} letters) and {sum(r['gene'] == 'g0492' for r in more_)} in the S1 gene "
     f"({s1[0]} or {s1[1]})", "dna: more inserts")
missed = {r["genome"] for r in pl if int(r["inserts"]) == 0}
rec = [r for r in s38 if r["genome"] in missed]
assert {r["dna_insert"] for r in rec} == {"51"} and {r["gene"] for r in rec} == {"g0484"}
need(f"{len({r['genome'] for r in rec})} of the {len(missed)} page-listed genomes that the main search missed "
     f"(finding 2) are among them, each with a 51-letter insert", "dna: recovered")
need(f"recovers {len({r['genome'] for r in rec})} of the {len(missed)} another way", "finding 2 pointer")
reps_ = {r["accession"] for r in T("../data/_listing/sar11_all.tsv") if r["is_rep"] == "1"}
r38 = [r for r in s38 if r["genome"] in reps_]
need(f"GTDB has {len(s38)} inserts in {len({r['genome'] for r in s38})} genomes, and the representatives "
     f"{len(r38)} in {len({r['genome'] for r in r38})}", "dna: totals")
bygene = Counter(r["gene"] for r in s38).most_common(1)[0]
assert bygene[0] == "g0484"
need(f"becomes the commonest, with {bygene[1]}", "dna: thioredoxin count")
long_ = [r for r in shown if int(r["dna_insert"]) > 60]
assert {r["gene"] for r in long_} == {"g0492"} and not [r for r in shown if int(r["dna_insert"]) < 38]
need(f"Not counted: {len(long_)} places in the S1 gene where other genomes are "
     f"{min(int(r['dna_insert']) for r in long_)}\u2013{max(int(r['dna_insert']) for r in long_)} letters shorter",
     "dna: long S1")
need(f"{sum(r['dna_insert'] == '130' for r in long_)} of them sit at 130", "dna: at the limit")
rall = [r for r in shown if r["genome"] in reps_]
need(f"With them the representatives would have {len(rall)} in {len({r['genome'] for r in rall})}",
     "dna: with long ones")

# ---------------------------------------------------------------- finding 9
hf = T("hairpin_free_pairs.tsv")           # every pair of hits with 38-60 letters too many between them
SPLIT = set("g0413 g0446 g0454 g0458 g0475 g0482 g0483 g0484 g0492 g0500 g0510 g0824 g1286".split())


def once_per_place(pairs):
    """Pairs whose stretches overlap (same genome, contig, gene, strand) are one place:
    keep the best-scoring pair; the place is a main call when any of its pairs is."""
    out, groups = [], {}
    for x in pairs:
        groups.setdefault((x["genome"], x["contig"], x["gene"], x["strand"]), []).append(x)
    for key in sorted(groups):
        todo = sorted(groups[key], key=lambda x: (int(x["between_start"]), int(x["between_end"])))
        while todo:
            cluster, reach = [todo.pop(0)], None
            reach = int(cluster[0]["between_end"])
            while todo and int(todo[0]["between_start"]) <= reach:
                reach = max(reach, int(todo[0]["between_end"]))
                cluster.append(todo.pop(0))
            top = dict(max(cluster, key=lambda x: (float(x["bits_first"]) + float(x["bits_second"]),
                                                   -int(x["between_start"]))))
            top["main_call"] = "1" if any(x["main_call"] == "1" for x in cluster) else "0"
            out.append(top)
    return out


col = {}
hfs = {(r["set"], r["both_matches_at_least_bits"]): r for r in T("hairpin_free.tsv")}
for name, main in (("gtdb", g), ("newer", n)):
    calls = [r for r in hf if r["set"] == name]
    mine = [m for m in main if fb(m) and m["gene"] in SPLIT]
    assert len(mine) == sum(fb(m) for m in main)
    # "found again" needs every pair of any length, which only the summary table has
    again = int(hfs[(name, "30")]["of_them_found_again"]) - sum(
        not fb(m) and m["gene"] in SPLIT and any(
            m["genome"] == x["genome"] and m["contig"] == x["contig"] and m["gene"] == x["gene"]
            and abs(int(m["hairpin_start"]) - int(x["between_start"])) <= 150 for x in calls) for m in main)
    weak = [x for x in once_per_place(calls) if x["main_call"] == "0"]
    good = [x for x in once_per_place([x for x in calls if float(x["min_bits"]) >= 30]) if x["main_call"] == "0"]
    col[name] = (len(mine), again, [x for x in good if x["frame"] != "open"],
                 [x for x in good if x["frame"] == "open"], weak)
need(f"| Found again without asking for a hairpin | {col['gtdb'][1]} | {col['newer'][1]} |", "hairpin-free: again")
need(f"| Further frame-breaking calls, both pieces at least 30 bits | {len(col['gtdb'][2])} | "
     f"{len(col['newer'][2])} |", "hairpin-free: further")
need(f"| Further open calls, both pieces at least 30 bits | {len(col['gtdb'][3])} | {len(col['newer'][3])} |",
     "hairpin-free: open")
xg = col["gtdb"][2]
cg = Counter(x["gene"] for x in xg)
st = [(int(x["longest_perfect_stem"]), int(x["its_gc_pairs"])) for x in xg]
need(f"In GTDB all {len(xg)} further frame-breaking calls (in {len({x['genome'] for x in xg})} genomes: "
     f"{cg['g0458']} in the histone deacetylase gene, {cg['g0475']} in *infA*) hold a perfectly paired stem of "
     f"{min(a_ for a_, b_ in st)}\u2013{max(a_ for a_, b_ in st)} pairs, {min(b_ for a_, b_ in st)} or "
     f"{max(b_ for a_, b_ in st)} of them G-C", "hairpin-free: stems")
assert max(b_ for a_, b_ in st) - min(b_ for a_, b_ in st) == 1
eighth = len(xg) / (col["gtdb"][0] + len(xg))
assert 0.11 < eighth < 0.14, eighth
xn = col["newer"][2]
rich = [x for x in xn if 5 <= int(x["longest_perfect_stem"]) <= 8
        and 2 * int(x["its_gc_pairs"]) >= int(x["longest_perfect_stem"])]
need(f"In the newer genomes {len(rich)} of the {len(xn)} hold such a stem (5\u20138 pairs, at least half G-C); "
     f"the other {len(xn) - len(rich)} do not", "hairpin-free: newer stems")
need(f"({len(col['gtdb'][4])} further ones in GTDB, {len(col['newer'][4])} in the newer genomes)",
     "hairpin-free: weak")
three = ([(r["genome"], r["gene"]) for r in g if fb(r)] + [(r["genome"], r["gene"]) for r in more_]
         + [(x["genome"], x["gene"]) for x in xg])
t_r = [x for x in three if x[0] in reps_]
need(f"GTDB has {len(three)} inserts in {len({x[0] for x in three})} genomes, and the representatives "
     f"{len(t_r)} in {len({x[0] for x in t_r})}", "three routes")
need(f"{len({r['genome'] for r in pl} & {x[0] for x in three})} of the page's {len(pl)} listed genomes are covered",
     "three routes: page-listed")
need(f"finds {h['found']}, and it invents none", "in short: planted")
need(f"Counting only inserts shown at the DNA level ({G_[3]} of the {G_[0]}, plus these {len(more_)})",
     "DNA level: what the 80 counts")
need(f"the {len(more_)} further ones of finding 8 and these {len(xg)}", "three routes: parts")
ge = [r for r in T("split_genes_GE-M12.tsv") if r["splits"]]
assert len(ge) == 1 and ge[0]["gene"] == "g0145" and ge[0]["splits"].startswith("16 letters")
need("16 letters in another gene (g0145)", "GE-M12: the one split")
np_ = T("newer_projects.tsv")
need(f"come from {len(np_)} projects, where the page has at least 12", "in short: projects")
need(f"{tot - tfb} of {tot} are ordinary length differences", "in short: random places")
need(f"For {G_[3]} of the {G_[0]}, another genome has the same stretch", "in short: DNA level")
need(f"a looser pass recovers {len({r['genome'] for r in rec})} of them", "in short: recovered")

# ---------------------------------------------------------------- findings 17-19
ac = {r["set"]: r for r in T("alleles_carriers.tsv")}["infA_core"]
al = {(r["set"], r["class"]): r for r in T("alleles.tsv")}
wi = [r for r in T("../data/loci/all.windows.tsv") if r["gene"] == "g0475" and r["class"] == "main"]
ncar = int(ac["genomes_with_a_main_call_in_the_gene"])
assert ncar == len({r["genome"] for r in wi}) and ac["of_them_with_a_second_whole_copy"] == "0"
need(f"{ncar} genomes have an insert in *infA* ({len({r['genome'] for r in wi if r['locus'][0] == 'G'})} in GTDB, "
     f"{len({r['genome'] for r in wi if r['locus'][0] == 'N'})} newer", "infA carriers")
need(f"None of the {ncar} has another copy", "no second copy")
need(f"while {c(int(ac['other_genomes_with_a_whole_copy']))} other genomes have a whole copy", "whole copies")
cutn = int(ac["of_them_gene_whole_once_the_insert_is_cut_out"])
lens_ = sorted(int(x.split(":")[0]) for x in ac["insert_letters_of_the_cut_alleles"].split(","))
need(f"In {cutn} of the {ncar} carriers", "cut alleles")
need(f"({lens_[0]}\u2013{lens_[-1]} of them)", "cut lengths")
need(f"{cutn - int(ac['of_those_with_a_stop_codon'])} of the {cutn} have no stop codon", "cut alleles without stop")
it, ir = al[("infA_core", "intact")], al[("infA_core", "interrupted")]
need(f"| Whole alleles | 118 against 32 | {c(int(it['synonymous']))} against {it['nonsynonymous']} "
     f"({c(int(it['distinct']))} distinct alleles) |", "whole alleles")
need(f"| 162 against 36 | {ir['synonymous']} against {ir['nonsynonymous']} ({ir['distinct']} distinct alleles) |",
     "interrupted alleles")
need(f"| New stop codons, whole alleles | \u2014 | {it['stop']}, where "
     f"{round(float(it['stops_expected_at_random']))} would be expected |", "stops, whole")
need(f"| 0, where 30\u201335 would be expected | {ir['stop']}, where "
     f"{round(float(ir['stops_expected_at_random']))} would be expected |", "stops, interrupted")
page_file = Path("data/page/page222.txt")     # a saved copy of the page; it is not in the repository
if page_file.exists():
    page = page_file.read_text(encoding="utf-8")
    assert "(162, compared with 36 nonsynonymous)" in page and "(118, compared with 32)" in page
    assert "infA changes were mostly nonsynonymous, unlike those in contigs" in page
    assert "were assumed to belong to the thioredoxin-like gene" in page
need(f"({100 * 36 / 198:.0f}% and {100 * 32 / 150:.0f}% of the changes alter the protein)", "page shares")
nchg = int(ir["synonymous"]) + int(ir["nonsynonymous"]) + int(ir["stop"])
need(f"about {round(float(ir['synonymous_expected_at_random']))} of the {nchg} in the interrupted alleles would "
     f"be silent; {ir['synonymous']} are", "silent expected")
assert abs(int(ir["nonsynonymous"]) / (int(ir["synonymous"]) + int(ir["nonsynonymous"])) - 0.25) < 0.005
need(f"against {100 * int(it['nonsynonymous']) / (int(it['synonymous']) + int(it['nonsynonymous'])):.0f}% in the "
     f"whole alleles", "share altering the protein")
need(f"with {nchg} changes the stop-codon test cannot tell anything here: "
     f"{round(float(ir['stops_expected_at_random']))} expected, {ir['stop']} seen", "stop test")
tx_ = al[("trx_core", "intact")]
assert al[("trx_core", "interrupted")]["alleles"] == "0" and tx_["stop"] == "0"
need(f"{c(int(tx_['synonymous']))} silent against {tx_['nonsynonymous']} protein-changing changes and no stop",
     "thioredoxin whole alleles")
need(f"mostly silent ({ir['synonymous']} against {ir['nonsynonymous']}), on few alleles", "in short: selection")
cc_ = T("contig_check.tsv")
hit = [r for r in cc_ if int(r["frame_breaking"]) > 0]
assert all(r["genes"] == "g0475" for r in hit)
studies_ = {1: "one", 2: "two", 3: "three"}[len({r["study"] for r in cc_})]
need(f"In the Logan assemblies of {len(cc_)} metagenome runs of {studies_} of the page's", "contig runs")
need(f"contigs of {len(hit)} runs", "contig hits")
assert sorted(x for r in hit for x in r["insert_lengths"].split(",")) == ["47", "47", "53", "54", "54"]

# ---------------------------------------------------------------- limits
bc = open(R + "batch_check.txt", encoding="utf-8").read()
m1 = re.search(r"with_searchsp: hits together (\d+), one per call (\d+), differing (\d+)", bc)
m2 = re.search(r"control_without_searchsp: hits together (\d+), one per call (\d+), differing (\d+) "
               r"\(of them >= 20 bits: (\d+)\)", bc)
need(f"{m1.group(3)} of {c(int(m1.group(1)))} reported matches differ", "batch check, with the setting")
need(f"{c(int(m2.group(3)))} of {c(int(m2.group(2)))} differ, {c(int(m2.group(4)))} of them at 20 bits or more",
     "batch check, without")
need(f"({vm['hits anywhere in the flanks']['gtdb_inserts']} instead of {len(g)}; finding 5)", "limits: the added cut")
for r in out:
    d_ = [x for x in dn if x["genome"] == r["genome"] and x["gene"] == r["gene"] and x["class"] == "main"]
    assert d_ and not any(x["dna_insert"] for x in d_), "a call outside the stretch has DNA-level support"

# ---------------------------------------------------------------- report
bad = [(t, w) for t, w, ok in checks if not ok]
print(f"{len(checks)} numbers checked, {len(bad)} not found in the README")
for t, w in bad:
    print(f"  MISSING ({w}): {t}")
sys.exit(1 if bad else 0)
