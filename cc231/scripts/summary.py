"""Apply the rules to the stored comparisons and write the result tables.

Reads COMPARE_DIR/loci.jsonl and pairs.jsonl (from compare_loci.py) and
LISTING_DIR/ncbi_report.tsv (which genomes come from a metagenome or a single cell), and
writes into OUT_DIR:

  species_table.tsv      per rule variant and Y1 class: species with a comparable pair, species
                         with a replacement, pair counts, Fisher's exact test against "none"
  species_calls.tsv      main rule: every species and class with its counts and the genomes
                         behind each replacement
  replacement_calls.tsv  main rule: every replacement between two haplotypes, with the letters
                         compared, the flank differences, Y1 state, contig-end and second-copy flags
  locus_states.tsv       main rule: number of GUN4-type gene ends per Y1 state, motif and tail
  control_calls.tsv      the same rule at the ends of other genes (base rate): every call
  page_named_genomes.tsv whether each of the page's 16 named assemblies takes part in a
                         replacement: per class under the main rule, and beside intact Y1 under
                         the two other flank rules
  class_overlap.tsv      main rule: species that have comparable pairs in two classes at once
                         (the rows of the species table are not separate samples)
  variant_species.tsv    per rule variant and class: the species that have a replacement

The class "none+tail" is the part of "none" in which a locus keeps the conserved gene tail
(my reading of the page's narrowed control). "control" rows are the ends of other genes.

Usage:
    python -I summary.py COMPARE_DIR LISTING_DIR OUT_DIR
"""
import collections
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pairs as P  # noqa: E402
import rules as R  # noqa: E402

SECOND_COPY_MATCHED = 1000
CLASSES = ["intact", "cut", "remnant", "motif", "none", "none+tail"]

# name -> (what differs from the main rule)
VARIANTS = [
    ("main", {}),
    ("min 20 letters", dict(cls=dict(min_len=20))),
    ("min 30 letters", dict(cls=dict(min_len=30))),
    ("unrelated: local score under 0.35 of length", dict(cls=dict(unrelated=0.35))),
    ("unrelated: local score under 0.65 of length", dict(cls=dict(unrelated=0.65))),
    ("flanks of 300 letters", dict(cls=dict(flank=300))),
    ("flanks with no difference", dict(cls=dict(max_diff=0))),
    ("flanks with up to 5 differences", dict(cls=dict(max_diff=5))),
    ("flanks fixed at signature and stop codon (not beside the stretch)", dict(fixed=True)),
    ("both flank rules at once", dict(strict=True)),
    ("an inserted or deleted run counts as one difference", dict(cls=dict(indel_as_one=True))),
    ("Y1 profile cover at least 80", dict(y1=dict(min_cov=80))),
    ("Y1 profile cover at least 110", dict(y1=dict(min_cov=110))),
    ("Y1 within 300 letters", dict(y1=dict(max_dist=300))),
    ("Y1 within 1000 letters", dict(y1=dict(max_dist=1000))),
    ("Y1 cut by contig end counted as intact", dict(cut_as_intact=True)),
    ("remnant from 10 bits", dict(y1=dict(remnant_score=10.0))),
    ("both loci in the same Y1 state", dict(same_state=True)),
    ("motif with at most 1 mismatch", dict(motif=dict(max_mismatch=1))),
    ("signature alone, no GUN4 profile", dict(gun4=dict(need_profile=False))),
    ("no locus within 1,000/2,000 letters of a contig end", dict(no_contig_end=True)),
    ("no locus with a similar second copy in its own genome", dict(no_second_copy=True)),
    ("each species in one class only, the most complete", dict(exclusive=True)),
    ("species needs two different haplotypes", dict(distinct_only=True)),
    ("no genome from a metagenome or single cell", dict(isolates_only=True)),
    ("stretches that look like an inversion not counted", dict(no_inversion=True)),
    ("ends of other genes (base rate)", dict(kind="control")),
]


# variants for which page_named_genomes.tsv is written
NAMED_VARIANTS = ["main", "flanks fixed at signature and stop codon (not beside the stretch)",
                  "an inserted or deleted run counts as one difference"]


def fisher(a, b, c, d):
    """Fisher's exact test on [[a, b], [c, d]]: (two-sided P, one-sided P that a is this high or higher)."""
    n1, n2, k = a + b, c + d, a + c
    if n1 == 0 or n2 == 0:
        return float("nan"), float("nan")

    def prob(x):
        return math.comb(n1, x) * math.comb(n2, k - x) / math.comb(n1 + n2, k)
    lo, hi = max(0, k - n2), min(n1, k)
    p_obs = prob(a)
    two = sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs * (1 + 1e-9))
    one = sum(prob(x) for x in range(a, hi + 1))
    return min(1.0, two), min(1.0, one)


def load(compare_dir, listing_dir):
    """Loci and pairs; each locus gets `_isolate` (its genome is not marked by NCBI as derived
    from a metagenome, a single cell or an environmental source)."""
    import csv
    notes = {}
    with open(Path(listing_dir) / "ncbi_report.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            notes[r["accession"]] = r["genome_notes"]
    loci = []
    with open(Path(compare_dir) / "loci.jsonl", encoding="utf-8") as fh:
        for line in fh:
            l = json.loads(line)
            note = notes.get(l["accession"])
            l["_isolate"] = note is not None and "derived from" not in note
            loci.append(l)
    prs = []
    with open(Path(compare_dir) / "pairs.jsonl", encoding="utf-8") as fh:
        for line in fh:
            prs.append(json.loads(line))
    return loci, prs


def at_contig_end(locus):
    return locus["left_avail"] < 1000 or locus["right_avail"] < 2000


def evaluate(loci, prs, variant):
    """Run one rule variant. Returns (table, calls, states):

    table   {class: {species: dict(pairs, repl, hap_pairs, hap_repl)}}
    calls   one dict per replacement between two haplotypes
    states  Counter of (Y1 state, has motif) over GUN4-type gene ends
    """
    y1_kw, motif_kw, gun4_kw, cls_kw = (variant.get(k, {}) for k in ("y1", "motif", "gun4", "cls"))
    by_hap = collections.defaultdict(list)
    states = collections.Counter()
    kind = variant.get("kind", "gun4")
    for l in loci:
        if l.get("kind", "gun4") != kind or (kind == "gun4" and not R.is_gun4(l, **gun4_kw)):
            continue
        if variant.get("isolates_only") and not l["_isolate"]:
            continue
        state = R.y1_state(l, **y1_kw)
        if variant.get("cut_as_intact") and state == "cut":
            state = "intact"
        l["_state"], l["_motif"], l["_tail"] = state, R.has_motif(l, **motif_kw), R.has_tail(l)
        states[(state, l["_motif"], l["_tail"])] += 1
        if l["hap"] is not None:
            if variant.get("no_contig_end") and at_contig_end(l):
                continue
            by_hap[(l["species"], l["hap"])].append(l)

    results = []                                       # (species, hap a, hap b, classification)
    for (species, hap), members in by_hap.items():      # one haplotype shared by several loci
        first = members[0]
        if len(members) > 1 and first["hap_sig"] >= cls_kw.get("flank", 600) \
                and first["hap_len"] - first["hap_after"] >= cls_kw.get("flank", 600):
            results.append((species, hap, hap, dict(comparable=True, replacement=False, best=None, anchor_ok=True)))
    for p in prs:
        if p.get("kind", "gun4") == kind and (p["species"], p["a"]) in by_hap and (p["species"], p["b"]) in by_hap:
            c = P.classify(p["rec"], p["anchors"], **cls_kw)
            if variant.get("no_inversion") and c["replacement"] \
                    and c["best"][8] >= 0.5 * min(c["best"][1], c["best"][3]):
                c["replacement"] = False
                c["comparable"] = c["anchor_ok"]
            if variant.get("strict"):
                c["replacement"] = c["replacement"] and c["anchor_ok"]
                c["comparable"] = c["anchor_ok"]
            if variant.get("fixed"):
                c["best"] = c["best_any"]
                c["replacement"] = c["anchor_ok"] and c["best_any"] is not None
                c["comparable"] = c["anchor_ok"]
            if c["comparable"]:
                results.append((p["species"], p["a"], p["b"], c))

    # A locus with a similar second copy in its own genome cannot be paired across genomes with
    # certainty. Similar = same haplotype, or the two windows share at least SECOND_COPY_MATCHED
    # letters in the chain of exact matches (whether or not the pair counts as comparable).
    second_copy = set()

    def flag(A, B):
        for x in A:
            for y in B:
                if x is not y and x["accession"] == y["accession"]:
                    second_copy.add((x["accession"], x["locus"]))
                    second_copy.add((y["accession"], y["locus"]))

    for members in by_hap.values():
        flag(members, members)
    for p in prs:
        if p.get("kind", "gun4") == kind and p["rec"]["matched"] >= SECOND_COPY_MATCHED:
            A, B = by_hap.get((p["species"], p["a"])), by_hap.get((p["species"], p["b"]))
            if A and B:
                flag(A, B)

    table = {c: collections.defaultdict(lambda: dict(pairs=0, repl=0, hap_pairs=0, hap_repl=0,
                                                     repl_genomes=set())) for c in CLASSES}
    calls = []
    for species, a, b, c in results:
        A, B = by_hap[(species, a)], by_hap[(species, b)]
        seen = collections.Counter()
        example = {}
        for i, x in enumerate(A):
            for y in (B if a != b else A[i + 1:]):
                if x["accession"] == y["accession"]:
                    continue
                if variant.get("no_second_copy") and ((x["accession"], x["locus"]) in second_copy
                                                      or (y["accession"], y["locus"]) in second_copy):
                    continue
                if variant.get("same_state") and x["_state"] != y["_state"]:
                    continue
                cl = R.pair_class(x["_state"], x["_motif"], y["_state"], y["_motif"])
                for cl in ([cl, "none+tail"] if cl == "none" and (x["_tail"] or y["_tail"]) else [cl]):
                    seen[cl] += 1
                    example.setdefault(cl, (x, y))
                    if c["replacement"]:
                        table[cl][species]["repl_genomes"].update((x["accession"], y["accession"]))
        if variant.get("distinct_only") and a == b:
            continue
        for cl, n in seen.items():
            t = table[cl][species]
            t["pairs"] += n
            t["hap_pairs"] += a != b
            if c["replacement"]:
                t["repl"] += n
                t["hap_repl"] += 1
                x, y = example[cl]
                e = c["best"]
                calls.append(dict(
                    species=species, y1_class=cl, hap_a=a, hap_b=b, locus_pairs=n,
                    genome_a=x["accession"], contig_a=x["contig"], sig_pos_a=x["sig_contig_pos"], strand_a=x["strand"],
                    genome_b=y["accession"], contig_b=y["contig"], sig_pos_b=y["sig_contig_pos"], strand_b=y["strand"],
                    signature_a=x["sig_aa"], signature_b=y["sig_aa"],
                    y1_a=x["_state"], y1_b=y["_state"], motif_a=int(x["_motif"]), motif_b=int(y["_motif"]),
                    tail_a=int(x["_tail"]), tail_b=int(y["_tail"]),
                    isolate_a=int(x["_isolate"]), isolate_b=int(y["_isolate"]),
                    letters_a=e[1], letters_b=e[3], edit_distance=e[4], local_score=e[5],
                    left_flank_diff=e[6], right_flank_diff=e[7], inverted_score=e[8],
                    inversion_like=int(e[8] >= 0.5 * min(e[1], e[3])),
                    start_after_signature=e[0] - x["hap_sig"], end_before_stop_codon_end=x["hap_after"] - (e[0] + e[1]),
                    fixed_flanks_ok=int(c["anchor_ok"]),
                    contig_end=int(any(at_contig_end(m) for m in A + B)),
                    second_copy=int(any((m["accession"], m["locus"]) in second_copy for m in A + B))))
    if variant.get("exclusive"):
        placed = set()
        for cl in CLASSES:
            if cl == "none+tail":
                table[cl] = {sp: v for sp, v in table[cl].items() if sp in table["none"]}
                continue
            table[cl] = {sp: v for sp, v in table[cl].items() if sp not in placed}
            placed.update(table[cl])
    return table, calls, states


def overlap_rows(table):
    """Number of species that have comparable pairs in two classes at once."""
    rows = []
    for i, a in enumerate(CLASSES):
        for b in CLASSES[i + 1:]:
            rows.append([a, b, len(set(table[a]) & set(table[b])),
                         len({s for s, v in table[a].items() if v["repl"]} & {s for s, v in table[b].items() if v["repl"]})])
    return rows


def table_rows(name, table):
    rows = []
    counts = {c: (len(table[c]), sum(1 for v in table[c].values() if v["repl"])) for c in CLASSES}
    for c in CLASSES:
        n, k = counts[c]
        two, one = fisher(counts["intact"][1], counts["intact"][0] - counts["intact"][1], k, n - k) \
            if c != "intact" else (float("nan"), float("nan"))
        rows.append([name, c, n, k, sum(v["pairs"] for v in table[c].values()),
                     sum(v["repl"] for v in table[c].values()),
                     sum(v["hap_pairs"] for v in table[c].values()),
                     sum(v["hap_repl"] for v in table[c].values()),
                     "" if c == "intact" else f"{two:.3g}", "" if c == "intact" else f"{one:.3g}"])
    return rows


def write(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


def main():
    compare_dir, listing_dir, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    loci, prs = load(compare_dir, listing_dir)
    rows, vrows, kept = [], [], {}
    for name, variant in VARIANTS:
        table, calls, states = evaluate(loci, prs, variant)
        rows += table_rows(name, table)
        vrows += [[name, c, sp, v["pairs"], v["repl"]] for c in CLASSES
                  for sp, v in sorted(table[c].items()) if v["repl"]]
        if name in NAMED_VARIANTS:
            kept[name] = table
        calls.sort(key=lambda c: (CLASSES.index(c["y1_class"]), c["species"], c["hap_a"], c["hap_b"]))
        cols = list(calls[0].keys()) if calls else ["species"]
        if variant.get("kind") == "control":
            calls = [c for c in calls if c["y1_class"] != "none+tail"]
            write(out / "control_calls.tsv", cols, [[c[k] for k in cols] for c in calls])
        if name != "main":
            continue
        write(out / "class_overlap.tsv", ["class_a", "class_b", "species_in_both", "species_with_replacement_in_both"],
              overlap_rows(table))
        write(out / "locus_states.tsv", ["y1_state", "motif", "tail", "gene_ends"],
              [[s, int(m), int(t), n] for (s, m, t), n in sorted(states.items())])
        srows = []
        for c in CLASSES:
            for species in sorted(table[c]):
                t = table[c][species]
                srows.append([c, species, t["pairs"], t["repl"], t["hap_pairs"], t["hap_repl"],
                              ",".join(sorted(t["repl_genomes"]))])
        write(out / "species_calls.tsv", ["y1_class", "species", "locus_pairs", "replacement_locus_pairs",
                                          "haplotype_pairs", "replacement_haplotype_pairs",
                                          "genomes_in_replacements"], srows)
        calls = [c for c in calls if c["y1_class"] != "none+tail"]
        write(out / "replacement_calls.tsv", cols, [[c[k] for k in cols] for c in calls])
        for r in table_rows(name, table):
            print(*r, sep="\t")
    named_path = Path(listing_dir) / "page_named.tsv"
    if named_path.exists():
        import csv
        with open(named_path, newline="", encoding="utf-8") as fh:
            named = list(csv.DictReader(fh, delimiter="\t"))
        nrows = []
        for r in named:
            acc = r["gtdb_accession"]

            def inside(variant, cl):
                return int(acc in kept[variant][cl].get(r["species"], {}).get("repl_genomes", ()))
            nrows.append([r["page_accession"], acc, r["species"], inside("main", "intact"),
                          inside("main", "remnant"), inside("main", "motif"), inside("main", "none"),
                          inside(NAMED_VARIANTS[1], "intact"), inside(NAMED_VARIANTS[2], "intact")])
        write(out / "page_named_genomes.tsv",
              ["page_accession", "gtdb_accession", "species", "in_replacement_beside_intact_y1",
               "beside_remnant", "beside_motif_only", "beside_neither",
               "beside_intact_y1_fixed_flanks", "beside_intact_y1_indel_as_one"], nrows)
    write(out / "variant_species.tsv", ["variant", "y1_class", "species", "locus_pairs", "replacement_locus_pairs"],
          vrows)
    write(out / "species_table.tsv",
          ["variant", "y1_class", "species", "species_with_replacement", "locus_pairs",
           "replacement_locus_pairs", "haplotype_pairs", "replacement_haplotype_pairs",
           "fisher_two_sided_vs_intact", "fisher_one_sided_vs_intact"], rows)


if __name__ == "__main__":
    main()
