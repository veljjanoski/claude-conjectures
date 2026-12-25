"""Group the small serine recombinase (SSR) genes, pick the groups that sit
upstream of arrays, and count repeats around them, with controls for the
selection.

The page does not publish its clade definitions; it says the three clades
"were identified by their position upstream of arrays", so part of its
615-against-16 is built in. Rules fixed here before counting:

  groups     intact SSR proteins clustered with MMseqs2 easy-cluster at 62%
             identity (the page's figure, there with DIAMOND), 80% coverage;
             also at 40%, 50% and 80% identity as alternatives
  owner      for each array, the nearest intact SSR gene lying wholly within
             the 10,000 letters before the array's first repeat, on EITHER
             strand (so the strand is not part of the selection)
  array-associated group
             a group whose members own at least MIN_ARRAYS (5) arrays in at
             least MIN_SPECIES (3) species
  label      "marine" when most member genomes are Flavobacteriaceae,
             "chryseo" when most are Weeksellaceae, else "other"

Counts: repeats in the four positions (downstream or upstream of the gene,
same or opposite strand) within 8,000 letters of intact SSR genes with
complete flanks.

Controls for the built-in part:
  no selection      all intact SSR genes pooled, and the groups NOT selected
  held-out          species are split at random in two halves; groups are
                    selected in one half (at least 3 arrays in 2 species) and
                    repeats are counted only at loci of the other half; both
                    directions added; N_SPLITS random splits. Only genomes
                    with a GTDB species are used here: NCBI-only genomes
                    without a species name could put one species in both
                    halves
  leave-one-genus-out   groups selected without one genus, counted in it
                    (all genomes; GTDB's split genera such as Maribacter_A
                    count with Maribacter, and NCBI's older names Muricauda
                    and Allomuricauda with Flagellimonas)
  random genes      the same counts around 20 random genes per genome
                    (collect.py)

  array ends        without selecting any group: is an intact SSR gene found
                    within 10 kb before the first repeat as often as within
                    10 kb after the last one?

Writes RESULTS/<tag>_ssr_groups.tsv, _group_table.tsv, _locus_counts.tsv,
_heldout.tsv, _array_upstream.tsv, _array_ends.tsv, _cooccurrence.tsv.

Usage:
    python -I clades.py RESULTS_DIR TAG MMSEQS TMP_DIR
"""
import csv
import random
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

IDENTITIES = (0.62, 0.40, 0.50, 0.80)
MAIN = 0.62
MIN_ARRAYS, MIN_SPECIES = 5, 3
HALF_MIN_ARRAYS, HALF_MIN_SPECIES = 3, 2
N_SPLITS = 200
QUADS = ("dn_same", "dn_anti", "up_same", "up_anti")


def read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, header, rows):
    with open(path, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def cluster(mmseqs, proteins, identity, tmp):
    """{gene id: group representative id} from MMseqs2 easy-cluster."""
    tmp = Path(tmp).resolve()
    tmp.mkdir(parents=True, exist_ok=True)
    if Path(mmseqs).exists():
        mmseqs = str(Path(mmseqs).resolve())
    tag = f"id{int(round(identity * 100))}"
    fasta = tmp / f"{tag}.faa"
    with open(fasta, "w", newline="\n") as fh:
        for i, (gid, seq) in enumerate(proteins):
            fh.write(f">p{i}\n{seq}\n")
    subprocess.run([mmseqs, "easy-cluster", str(fasta), str(tmp / tag), str(tmp / (tag + "_tmp")),
                    "--min-seq-id", str(identity), "-c", "0.8", "--cov-mode", "0",
                    "--threads", "4", "-v", "1"], check=True, stdout=subprocess.DEVNULL)
    out = {}
    with open(tmp / f"{tag}_cluster.tsv") as fh:
        for line in fh:
            rep, member = line.split()
            out[proteins[int(member[1:])][0]] = proteins[int(rep[1:])][0]
    return out


def owners(arrays, intact):
    """[(array row, owner, all)]: `all` lists the intact SSR genes within
    10 kb upstream of the first repeat as (gene id, 'same' or 'anti'), nearest
    first; `owner` is the nearest one or None."""
    out = []
    for a in arrays:
        near = []
        for item in filter(None, a["ssr_genes_within_10kb_upstream"].split(";")):
            gi, dist, side, state, kind = item.split(":")
            gid = f"{a['accession']}|{gi}"
            if gid in intact:
                near.append((gid, side))               # the list is sorted by distance
        out.append((a, near[0] if near else None, near))
    return out


def select(owned, group_of, species_of, genomes=None, min_arrays=MIN_ARRAYS, min_species=MIN_SPECIES):
    """Groups owning >= min_arrays arrays in >= min_species species.
    `genomes` restricts the arrays that count to those genomes."""
    n_arrays, species = Counter(), defaultdict(set)
    for a, owner, _ in owned:
        if owner is None or (genomes is not None and a["accession"] not in genomes):
            continue
        g = group_of[owner[0]]
        n_arrays[g] += 1
        species[g].add(species_of[a["accession"]])
    return {g for g in n_arrays if n_arrays[g] >= min_arrays and len(species[g]) >= min_species}, n_arrays, species


def quad_sum(loci):
    q = Counter()
    for r in loci:
        for k in QUADS:
            q[k] += int(r[k + "_marine"]) + int(r[k + "_chryseo"])
    return q


def share(q):
    total = sum(q[k] for k in QUADS)
    return f"{100 * q['dn_same'] / total:.1f}" if total else "NA"


def count_row(label, loci):
    q = quad_sum(loci)
    with_rep = sum(1 for r in loci if any(int(r[k + c]) for k in QUADS for c in ("_marine", "_chryseo")))
    return [label, len(loci), with_rep, q["dn_same"], q["dn_anti"], q["up_same"], q["up_anti"],
            q["dn_anti"] + q["up_same"] + q["up_anti"], share(q)]


def main():
    results, tag, mmseqs, tmp = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
    genomes = {g["accession"]: g for g in read(results / f"{tag}_genomes.tsv")}
    species_of = {a: g["species"] for a, g in genomes.items()}
    ssr = read(results / f"{tag}_ssr.tsv")
    arrays = read(results / f"{tag}_arrays.tsv")
    for r in ssr:
        r["id"] = f"{r['accession']}|{r['gene']}"
    intact = {r["id"]: r for r in ssr if r["intact"] == "1"}
    proteins = {}
    with open(results / f"{tag}_ssr.faa") as fh:
        for line in fh:
            if line.startswith(">"):
                gid = line[1:].strip()
            else:
                proteins[gid] = line.strip()
    plist = sorted((gid, proteins[gid]) for gid in intact)
    groups = {idn: cluster(mmseqs, plist, idn, tmp) for idn in IDENTITIES}
    owned = owners(arrays, intact)

    # ---- the groups, per identity level
    sel = {}
    for idn in IDENTITIES:
        sel[idn] = select(owned, groups[idn], species_of)
    g_main = groups[MAIN]
    selected, n_owned, sp_owned = sel[MAIN]
    members = defaultdict(list)
    for gid, g in g_main.items():
        members[g].append(gid)

    def label_of(g):
        fam = Counter(genomes[gid.split("|")[0]]["family"] for gid in members[g])
        top, n = fam.most_common(1)[0]
        if 2 * n <= len(members[g]):
            return "other"
        return {"Flavobacteriaceae": "marine", "Weeksellaceae": "chryseo"}.get(top, "other")

    label = {g: label_of(g) for g in members}
    write(results / f"{tag}_ssr_groups.tsv",
          ["accession", "gene", "group62", "group40", "group50", "group80", "array_associated", "label"],
          [[gid.split("|")[0], gid.split("|")[1], g_main[gid], groups[0.40][gid], groups[0.50][gid],
            groups[0.80][gid], int(g_main[gid] in selected), label[g_main[gid]]] for gid in sorted(intact)])

    flanked = [r for r in intact.values() if r["complete_flanks"] == "1"]
    by_group = defaultdict(list)
    for r in flanked:
        by_group[g_main[r["id"]]].append(r)
    rows = []
    for g in sorted(members, key=lambda g: (-n_owned[g], -len(members[g]), g)):
        gen = Counter(genomes[gid.split("|")[0]]["genus"] for gid in members[g])
        q = quad_sum(by_group[g])
        rows.append([g, label[g], int(g in selected), len(members[g]),
                     len({species_of[gid.split("|")[0]] for gid in members[g]}),
                     n_owned[g], len(sp_owned[g]), len(by_group[g]),
                     q["dn_same"], q["dn_anti"], q["up_same"], q["up_anti"], share(q),
                     ";".join(f"{k}:{v}" for k, v in gen.most_common(3)), proteins[g][:30]])
    write(results / f"{tag}_group_table.tsv",
          ["group62", "label", "array_associated", "members", "species", "arrays_owned", "species_owning",
           "loci_complete_flanks", "dn_same", "dn_anti", "up_same", "up_anti", "pct_dn_same",
           "top_genera", "protein_start"], rows)

    # ---- the count the page reports, and its unselected controls
    reps = {a for a, g in genomes.items() if g["set"] in ("gtdb-rep",)}
    out = []
    in_sel = [r for r in flanked if g_main[r["id"]] in selected]
    not_sel = [r for r in flanked if g_main[r["id"]] not in selected]
    out.append(count_row("array-associated groups (selected as on the page; partly built in)", in_sel))
    for lab in ("marine", "chryseo", "other"):
        out.append(count_row(f"  of which labelled {lab}", [r for r in in_sel if label[g_main[r['id']]] == lab]))
    out.append(count_row("  one genome per species (GTDB representatives only)", [r for r in in_sel if r["accession"] in reps]))
    out.append(count_row("all intact SSR genes, no selection", flanked))
    out.append(count_row("  one genome per species (GTDB representatives only)", [r for r in flanked if r["accession"] in reps]))
    out.append(count_row("intact SSR genes outside the array-associated groups", not_sel))
    out.append(count_row("  one genome per species (GTDB representatives only)", [r for r in not_sel if r["accession"] in reps]))
    for idn in IDENTITIES[1:]:
        s = sel[idn][0]
        out.append(count_row(f"array-associated groups, clustering at {int(round(idn * 100))}% identity "
                             f"({len(s)} groups)", [r for r in flanked if groups[idn][r["id"]] in s]))
    for ma, ms in ((3, 2), (10, 5)):
        s = select(owned, g_main, species_of, min_arrays=ma, min_species=ms)[0]
        out.append(count_row(f"array-associated groups, threshold {ma} arrays in {ms} species ({len(s)} groups)",
                             [r for r in flanked if g_main[r["id"]] in s]))
    typical = {a for a, g in genomes.items() if g["ncbi_atypical"] == "0"}
    out.append(count_row("array-associated groups, without the NCBI assemblies flagged atypical",
                         [r for r in in_sel if r["accession"] in typical]))
    ctrl = [r for r in read(results / f"{tag}_control_genes.tsv") if r["complete_flanks"] == "1"]
    qc = Counter()
    for r in ctrl:
        for k in QUADS:
            qc[k] += int(r[k])
    out.append(["random genes (20 per genome)", len(ctrl), sum(1 for r in ctrl if any(int(r[k]) for k in QUADS)),
                qc["dn_same"], qc["dn_anti"], qc["up_same"], qc["up_anti"],
                qc["dn_anti"] + qc["up_same"] + qc["up_anti"], share(qc)])
    header = ["set_of_loci", "loci", "loci_with_a_repeat", "dn_same", "dn_anti", "up_same", "up_anti",
              "not_dn_same", "pct_dn_same"]
    write(results / f"{tag}_locus_counts.tsv", header, out)

    # ---- held-out controls
    classified = {a for a, g in genomes.items() if g["set"] != "ncbi-genus"}
    species = sorted({species_of[a] for a in classified})
    held = []
    rng = random.Random("cc225:heldout")
    for split in range(N_SPLITS):
        half = set(rng.sample(species, len(species) // 2))
        ga = {a for a in classified if species_of[a] in half}
        gb = classified - ga
        q, n_loci, n_groups = Counter(), 0, 0
        for disc, test in ((ga, gb), (gb, ga)):
            s = select(owned, g_main, species_of, genomes=disc,
                       min_arrays=HALF_MIN_ARRAYS, min_species=HALF_MIN_SPECIES)[0]
            loci = [r for r in flanked if r["accession"] in test and g_main[r["id"]] in s]
            q.update(quad_sum(loci))
            n_loci += len(loci)
            n_groups += len(s)
        held.append(["species-split", split, n_groups, n_loci] + [q[k] for k in QUADS] + [share(q)])
    broad = {a: g["genus"].split("_")[0] for a, g in genomes.items()}
    genera = sorted(set(broad.values()))
    tot, tot_loci = Counter(), 0
    for genus in genera:
        test = {a for a in genomes if broad[a] == genus}
        s = select(owned, g_main, species_of, genomes=set(genomes) - test)[0]
        loci = [r for r in flanked if r["accession"] in test and g_main[r["id"]] in s]
        if loci:
            q = quad_sum(loci)
            held.append(["leave-one-genus-out", genus, len(s), len(loci)] + [q[k] for k in QUADS] + [share(q)])
            tot.update(q)
            tot_loci += len(loci)
    held.append(["leave-one-genus-out", "ALL GENERA ADDED", "", tot_loci] + [tot[k] for k in QUADS] + [share(tot)])
    sp = [r for r in held if r[0] == "species-split"]
    if sp:
        shares = sorted(float(r[8]) for r in sp if r[8] != "NA")
        if shares:
            med = statistics.median(shares)
            lo, hi = shares[int(0.025 * len(shares))], shares[min(len(shares) - 1, int(0.975 * len(shares)))]
            held.append(["species-split", "MEDIAN (2.5%-97.5%) of pct_dn_same", "", statistics.median(r[3] for r in sp),
                         statistics.median(r[4] for r in sp), statistics.median(r[5] for r in sp),
                         statistics.median(r[6] for r in sp), statistics.median(r[7] for r in sp),
                         f"{med:.1f} ({lo:.1f}-{hi:.1f})"])
    write(results / f"{tag}_heldout.tsv",
          ["control", "split_or_genus", "groups_selected", "loci_counted"] + list(QUADS) + ["pct_dn_same"], held)

    # ---- arrays: is there an intact SSR gene within 10 kb upstream?
    arows = []
    for name, subset in (("all genomes", None), ("one genome per species (GTDB representatives)", reps)):
        aa = [x for x in owned if subset is None or x[0]["accession"] in subset]
        assessed = [x for x in aa if x[0]["assessed_10kb"] == "1"]
        any_intact = [x for x in assessed if x[1] is not None]
        same = [x for x in any_intact if any(side == "same" for _, side in x[2])]
        in_selected = [x for x in any_intact if any(g_main[gid] in selected for gid, _ in x[2])]
        any_ssr = [x for x in assessed if x[0]["ssr_genes_within_10kb_upstream"]]
        arows.append([name, len(aa), len(assessed), len(any_intact), len(assessed) - len(any_intact), len(same),
                      len(in_selected), len(assessed) - len(in_selected), len(any_ssr)])
    write(results / f"{tag}_array_upstream.tsv",
          ["genomes", "arrays", "assessed_arrays", "with_intact_ssr_upstream", "without_intact_ssr_upstream",
           "with_intact_ssr_upstream_same_strand", "with_array_associated_group_gene_upstream",
           "without_array_associated_group_gene_upstream", "with_any_serine_recombinase_gene_or_fragment_upstream"], arows)

    # ---- mirror control: is an intact SSR gene as often AFTER the last repeat as BEFORE the first?
    # No group is selected here, so nothing is built in.
    def intact_items(field, acc):
        out = []
        for item in filter(None, field.split(";")):
            gi, dist, side, state, kind = item.split(":")
            if f"{acc}|{gi}" in intact:
                out.append(side)
        return out

    mrows = []
    for name, subset in (("all genomes", None), ("one genome per species (GTDB representatives)", reps)):
        both = [a for a in arrays if a["assessed_10kb"] == "1" and a["assessed_10kb_after"] == "1"
                and (subset is None or a["accession"] in subset)]
        c = Counter()
        for a in both:
            b = intact_items(a["ssr_genes_within_10kb_upstream"], a["accession"])
            f = intact_items(a["ssr_genes_within_10kb_after_last_repeat"], a["accession"])
            c["before only" if b and not f else "after only" if f and not b else "both" if b else "neither"] += 1
            c["before, same strand"] += "same" in b
            c["before, opposite strand"] += "anti" in b
            c["after, same strand"] += "same" in f
            c["after, opposite strand"] += "anti" in f
            c["inside"] += int(a["intact_ssr_genes_between_first_and_last_repeat"]) > 0
        mrows.append([name, len(both), c["before only"], c["after only"], c["both"], c["neither"],
                      c["before, same strand"], c["before, opposite strand"], c["after, same strand"],
                      c["after, opposite strand"], c["inside"]])
    write(results / f"{tag}_array_ends.tsv",
          ["genomes", "arrays_with_10kb_on_both_sides", "intact_ssr_before_first_repeat_only",
           "intact_ssr_after_last_repeat_only", "both", "neither", "arrays_with_one_before_on_same_strand",
           "arrays_with_one_before_on_opposite_strand", "arrays_with_one_after_on_same_strand",
           "arrays_with_one_after_on_opposite_strand", "arrays_with_one_between_first_and_last_repeat"], mrows)

    # ---- do genomes with these genes carry arrays more often?
    has_sel = {gid.split("|")[0] for gid in intact if g_main[gid] in selected}
    has_ssr = {gid.split("|")[0] for gid in intact}
    crows = []
    for name, subset in (("all genomes", set(genomes)), ("one genome per species (GTDB representatives)", reps)):
        for what, having in (("array-associated group gene", has_sel), ("any intact SSR gene", has_ssr)):
            a = sum(1 for g in subset if g in having and int(genomes[g]["arrays"]) > 0)
            b = sum(1 for g in subset if g in having and int(genomes[g]["arrays"]) == 0)
            c = sum(1 for g in subset if g not in having and int(genomes[g]["arrays"]) > 0)
            d = sum(1 for g in subset if g not in having and int(genomes[g]["arrays"]) == 0)
            crows.append([name, what, a, b, c, d,
                          f"{100 * a / (a + b):.1f}" if a + b else "NA", f"{100 * c / (c + d):.1f}" if c + d else "NA"])
    write(results / f"{tag}_cooccurrence.tsv",
          ["genomes", "gene", "with_gene_with_arrays", "with_gene_no_arrays", "no_gene_with_arrays",
           "no_gene_no_arrays", "pct_with_arrays_given_gene", "pct_with_arrays_given_no_gene"], crows)

    print(f"{len(intact)} intact SSR genes in {len(members)} groups at 62%; {len(selected)} array-associated")
    for r in out[:9]:
        print("  ", r)
    print("   held-out:", held[-1], "| leave-one-genus-out:", [h for h in held if h[1] == "ALL GENERA ADDED"][0][3:])


if __name__ == "__main__":
    main()
