"""Counts of repeats and half-sites, with variants and shuffled controls.

Reads the three tables written by collect.py and writes, next to them:

    PREFIX_headline.tsv   the page's four headline counts, under every reading
    PREFIX_split.tsv      the main reading split by place, coding status and unit
    PREFIX_gaps.tsv       how far before the repeat the half-site ends
    PREFIX_shuffle.tsv    the same counts after shuffling the DNA before each repeat
    PREFIX_other.tsv      half-sites before repeats of every other unit
    PREFIX_by_family.tsv  the main reading family by family
    PREFIX_layout.tsv     where the repeats near the gene lie relative to it

Genome groups: "gene" = at least one copy under the rule in use; "control" =
no protein passing even the loose rule; "fragment" = the rest (loose hits only).

Usage:
    python -I halfsite_stats.py LIST.tsv PREFIX N_SHUFFLES
"""
import csv
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ssr  # noqa: E402

TARGET = ("AAG", "AAGC")
BOTH = ssr.HALF_SITES

# name, rule, near (letters), minimum length, gap window, which sites
VARIANTS = [
    ("main", "main", 5000, 20, (0, 3), BOTH),
    ("rule strict", "strict", 5000, 20, (0, 3), BOTH),
    ("rule loose", "loose", 5000, 20, (0, 3), BOTH),
    ("near 3 kb", "main", 3000, 20, (0, 3), BOTH),
    ("near 8 kb", "main", 8000, 20, (0, 3), BOTH),
    ("near 10 kb", "main", 10000, 20, (0, 3), BOTH),
    ("length 15+", "main", 5000, 15, (0, 3), BOTH),
    ("length 25+", "main", 5000, 25, (0, 3), BOTH),
    ("gap 0-1", "main", 5000, 20, (0, 1), BOTH),
    ("gap -2 to 3", "main", 5000, 20, (-2, 3), BOTH),
    ("gap 0-8", "main", 5000, 20, (0, 8), BOTH),
    ("gap -3 to 8", "main", 5000, 20, (-3, 8), BOTH),
    ("TTGC only", "main", 5000, 20, (0, 3), ("TTGC",)),
]


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(text):
    return int(text) if text not in ("", None) else None


def write(path, header, rows):
    with open(path, "w", newline="\n") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


def group_of(genome, rule="main"):
    if int(genome["copies_" + rule]) > 0:
        return "gene"
    return "control" if int(genome["copies_loose"]) == 0 else "fragment"


def coding_label(r):
    if r["coding"] == "coding":
        return "inside a gene, same strand" if r["sense"] == "1" else "inside a gene, other strand"
    return {"noncoding": "outside genes", "partial": "at a gene edge"}[r["coding"]]


def main():
    listing, prefix, n_shuffles = sys.argv[1], sys.argv[2], int(sys.argv[3])
    taxonomy = {r["accession"]: r.get("gtdb_taxonomy", "") for r in read(listing)}
    genomes = {g["accession"]: g for g in read(prefix + "_genomes.tsv")}
    repeats = read(prefix + "_repeats.tsv")
    for r in repeats:
        r["_len"] = int(r["length"])
        r["_sites"] = ssr.decode_sites(r["sites"])
        r["_sites_opp"] = ssr.decode_sites(r["sites_opp"])
        r["_target"] = r["class"] in TARGET
    target = [r for r in repeats if r["_target"]]

    # ---- headline, every reading
    rows = []
    for name, rule, near, min_len, (lo, hi), which in VARIANTS:
        grp = {a: group_of(g, rule) for a, g in genomes.items()}
        n_gene = sum(v == "gene" for v in grp.values())
        n_ctrl = sum(v == "control" for v in grp.values())
        near_g, any_g, ctrl_g = set(), set(), set()
        c = Counter()
        for r in target:
            if r["_len"] < min_len:
                continue
            g = grp[r["accession"]]
            site = ssr.has_site(r["_sites"], lo, hi, which=which)
            if g == "gene":
                any_g.add(r["accession"])
                d = num(r["distance_" + rule])
                place = "near" if d is not None and d <= near else "far"
                if place == "near":
                    near_g.add(r["accession"])
                c[place] += 1
                c[place + "_site"] += site
            elif g == "control":
                ctrl_g.add(r["accession"])
                c["control"] += 1
                c["control_site"] += site
            else:
                c["fragment"] += 1
                c["fragment_site"] += site
        rows.append([name, rule, near, min_len, lo, hi, "+".join(which),
                     n_gene, len(near_g), c["near"], c["near_site"],
                     n_ctrl, len(ctrl_g), c["control"], c["control_site"],
                     len(any_g), c["far"], c["far_site"],
                     sum(v == "fragment" for v in grp.values()), c["fragment"], c["fragment_site"]])
    write(prefix + "_headline.tsv",
          ["reading", "rule", "near_bp", "min_len", "gap_lo", "gap_hi", "sites",
           "gene_genomes", "gene_genomes_with_near_repeat", "near_repeats", "near_repeats_with_site",
           "control_genomes", "control_genomes_with_repeat", "control_repeats", "control_repeats_with_site",
           "gene_genomes_with_repeat_anywhere", "far_repeats", "far_repeats_with_site",
           "fragment_genomes", "fragment_repeats", "fragment_repeats_with_site"], rows)

    # ---- main reading: place of every target repeat of 20+
    grp = {a: group_of(g) for a, g in genomes.items()}

    def place_of(r):
        g = grp[r["accession"]]
        if g != "gene":
            return g
        d = num(r["distance_main"])
        return "near" if d is not None and d <= 5000 else "far"

    main_reps = [r for r in target if r["_len"] >= 20]
    for r in main_reps:
        r["_place"] = place_of(r)
        r["_site"] = ssr.has_site(r["_sites"], 0, 3)

    split = defaultdict(lambda: [0, 0])
    for r in main_reps:
        for key in (("all", "all"), ("coding", coding_label(r)), ("unit", r["class"]),
                    ("coding and unit", coding_label(r) + ", " + r["class"])):
            cell = split[(r["_place"],) + key]
            cell[0] += 1
            cell[1] += r["_site"]
    write(prefix + "_split.tsv", ["place", "split_by", "value", "repeats", "with_site"],
          [list(k) + v for k, v in sorted(split.items())])

    gaps = Counter()
    for r in main_reps:
        if not r["_sites"]:
            gaps[(r["_place"], "none", "")] += 1
        for g, s, _gg in r["_sites"]:
            gaps[(r["_place"], g, s)] += 1
    write(prefix + "_gaps.tsv", ["place", "gap", "site", "count"],
          [list(k) + [v] for k, v in sorted(gaps.items(), key=lambda kv: (kv[0][0], str(kv[0][1]), kv[0][2]))])

    # ---- shuffled controls: the DNA before each repeat is shuffled, the repeat kept
    rows = []
    for kind in ("dinuc", "mono"):
        for width in (50, 30):
            for (lo, hi) in ((0, 3), (-2, 3)):
                totals = defaultdict(lambda: [0] * n_shuffles)
                seen = Counter()
                obs = Counter()
                for i, r in enumerate(main_reps):
                    f = r["flank5"] if r["flank5"] != "." else ""
                    part = f[-width:]
                    if len(part) < width or "N" in part:
                        continue
                    seen[r["_place"]] += 1
                    obs[r["_place"]] += ssr.has_site(r["_sites"], lo, hi)
                    rng = ssr.make_rng("shuffle", kind, width, r["accession"], r["contig"], r["start"])
                    fn = ssr.shuffle_dinuc if kind == "dinuc" else ssr.shuffle_mono
                    head = f[:-width]
                    t = totals[r["_place"]]
                    for k in range(n_shuffles):
                        if ssr.has_site(ssr.half_sites(head + fn(part, rng), r["run_head"], lo, hi), lo, hi):
                            t[k] += 1
                for place in sorted(seen):
                    t = sorted(totals[place])
                    rows.append([kind, width, lo, hi, place, seen[place], obs[place],
                                 round(sum(t) / n_shuffles, 2), t[int(0.025 * (n_shuffles - 1))],
                                 t[int(round(0.975 * (n_shuffles - 1)))], t[-1]])
    write(prefix + "_shuffle.tsv",
          ["shuffle", "letters_shuffled", "gap_lo", "gap_hi", "place", "repeats", "observed_with_site",
           "shuffled_mean", "shuffled_2.5pct", "shuffled_97.5pct", "shuffled_max"], rows)

    # ---- every other repeat unit (the background rate)
    rows = []
    tot = defaultdict(lambda: [0, 0, 0])
    for a, g in genomes.items():
        t = tot[grp[a]]
        t[0] += int(g["other20"])
        t[1] += int(g["other20_site03"])
        t[2] += int(g["other20_site_m2_3"])
    for place in sorted(tot):
        rows.append(["other units, whole genome", place + " genomes"] + tot[place] + [""])
    near_other = [0, 0, 0, 0]
    for r in repeats:
        if r["_target"] or r["_len"] < 20 or grp[r["accession"]] != "gene":
            continue
        d = num(r["distance_main"])
        if d is None or d > 5000:
            continue
        near_other[0] += 1
        near_other[1] += ssr.has_site(r["_sites"], 0, 3)
        near_other[2] += ssr.has_site(r["_sites"], -2, 3)
        near_other[3] += ssr.has_site(r["_sites"], 0, 3) or ssr.has_site(r["_sites_opp"], 0, 3)
    rows.append(["other units, within 5 kb of the gene", "gene genomes"] + near_other)
    write(prefix + "_other.tsv", ["repeats", "genomes", "count", "with_site_gap_0_3",
                                  "with_site_gap_m2_3", "with_site_either_end_gap_0_3"], rows)

    # ---- family by family
    fam = defaultdict(Counter)
    for a, g in genomes.items():
        t = taxonomy.get(a, "").split(";")
        key = (t[1], t[4]) if len(t) > 4 else ("", g.get("family", ""))
        fam[key][grp[a] + "_genomes"] += 1
    with_near, with_ctrl = set(), set()
    for r in main_reps:
        a = r["accession"]
        t = taxonomy.get(a, "").split(";")
        key = (t[1], t[4]) if len(t) > 4 else ("", genomes[a].get("family", ""))
        p = r["_place"]
        fam[key][p + "_repeats"] += 1
        fam[key][p + "_site"] += r["_site"]
        if p == "near" and a not in with_near:
            with_near.add(a)
            fam[key]["gene_genomes_near"] += 1
        if p == "control" and a not in with_ctrl:
            with_ctrl.add(a)
            fam[key]["control_genomes_rep"] += 1
    cols = ["gene_genomes", "gene_genomes_near", "near_repeats", "near_site", "far_repeats", "far_site",
            "control_genomes", "control_genomes_rep", "control_repeats", "control_site",
            "fragment_genomes", "fragment_repeats", "fragment_site"]
    write(prefix + "_by_family.tsv", ["phylum", "family"] + cols,
          [list(k) + [v[c] for c in cols] for k, v in sorted(fam.items())])

    # ---- layout near the gene
    lay = Counter()
    for r in main_reps:
        if r["_place"] != "near":
            continue
        d = int(r["distance_main"])
        band = "0" if d == 0 else "1-500" if d <= 500 else "501-2000" if d <= 2000 else "2001-5000"
        lay[(r["class"], r["side"], "same strand" if r["same_strand"] == "1" else "other strand",
             band, coding_label(r))] += 1
    write(prefix + "_layout.tsv", ["unit", "side", "strand", "distance", "coding", "repeats"],
          [list(k) + [v] for k, v in sorted(lay.items())])
    first = read(prefix + "_headline.tsv")[0]
    print("main reading:", ", ".join(f"{k}={v}" for k, v in first.items()))


if __name__ == "__main__":
    main()
