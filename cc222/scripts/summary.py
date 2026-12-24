"""Collect the result tables that the README quotes, from the outputs in data/.

Every table is written to results/. A section whose inputs are missing is
skipped with a note. Nothing is decided here: the script counts lines of the
outputs of the other scripts.

Usage, from the cc222 folder:
    python -I scripts/summary.py
"""
import csv
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

D = Path("data")
R = Path("results")
REGION = (413, 510)            # reference genes g0413..g0510, the stretch that holds the insert genes
PAGE = {"gtdb_reps": (1251, 55, 48), "newer": (8644, None, 138)}


def T(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def W(name, header, rows):
    R.mkdir(exist_ok=True)
    with open(R / name, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"  wrote results/{name} ({len(rows)} rows)")


def breaks(r):
    return r["frame"] in ("shift", "stop")


def in_region(r):
    return REGION[0] <= int(r["gene"][1:]) <= REGION[1]


def count(loci, genomes):
    """(inserts, genomes with one, frame-breaking inserts, genomes with one) among `genomes`."""
    rs = [r for r in loci if r["genome"] in genomes]
    fb = [r for r in rs if breaks(r)]
    return len(rs), len({r["genome"] for r in rs}), len(fb), len({r["genome"] for r in fb})


def survey():
    listing = {r["accession"]: r for r in T(D / "_listing/sar11_all.tsv")}
    ncbi = {r["accession"]: r for r in T(D / "_listing/sar11_all_ncbi.tsv")}
    loci = T(D / "calls_gtdb/loci.tsv")
    scanned = {r["genome"] for r in T(D / "calls_gtdb/genome_counts.tsv")}
    rows = []

    def add(label, genomes):
        genomes = set(genomes) & scanned
        rows.append((label, len(genomes)) + count(loci, genomes))

    add("GTDB SAR11, all genomes", listing)
    add("GTDB SAR11, species representatives", [a for a in listing if listing[a]["is_rep"] == "1"])
    add("GTDB SAR11, cultured (NCBI source: isolate)", [a for a in listing if ncbi[a]["source"] == "isolate"])
    add("GTDB SAR11, not cultured", [a for a in listing if ncbi[a]["source"] != "isolate"])
    top = Counter(ncbi[a]["bioproject"] for a in listing).most_common(1)[0][0]
    add(f"GTDB SAR11, project {top}", [a for a in listing if ncbi[a]["bioproject"] == top])
    add(f"GTDB SAR11, all other projects", [a for a in listing if ncbi[a]["bioproject"] != top])
    add("GTDB SAR11, genus Pelagibacter", [a for a in listing if listing[a]["gtdb_genus"] == "g__Pelagibacter"])
    add("GTDB SAR11, other genera", [a for a in listing if listing[a]["gtdb_genus"] != "g__Pelagibacter"])
    add("GTDB SAR11, the 49 genomes the page lists",
        [a for a in listing if listing[a]["page_named"] == "1" and listing[a]["role"] != "reference"])
    add("GTDB SAR11, representatives the page does not list",
        [a for a in listing if listing[a]["is_rep"] == "1" and listing[a]["page_named"] != "1"])

    newer_loci = []
    if (D / "calls_newer/loci.tsv").exists():
        newer_loci = T(D / "calls_newer/loci.tsv")
        nscanned = {r["genome"] for r in T(D / "calls_newer/genome_counts.tsv")}
        nn = {r["accession"]: r for r in T(D / "_listing/ncbi_newer_raw.tsv")}
        rows.append(("Newer NCBI genomes, all", len(nscanned)) + count(newer_loci, nscanned))
        for src in sorted({nn[a]["source"] for a in nscanned}):
            g = {a for a in nscanned if nn[a]["source"] == src}
            rows.append((f"Newer NCBI genomes, NCBI source: {src}", len(g)) + count(newer_loci, g))
        fb_car = {r["genome"] for r in newer_loci if breaks(r)}
        proj = Counter(nn[a]["bioproject"] for a in fb_car)
        W("newer_projects.tsv", ["bioproject", "genomes_scanned", "genomes_with_frame_breaking_insert"],
          [(p, sum(nn[a]["bioproject"] == p for a in nscanned), n) for p, n in sorted(proj.items(), key=lambda x: (-x[1], x[0]))])     # ties by name, so the order is fixed
    else:
        print("  (no newer-genome calls yet)")
    W("survey.tsv", ["set", "genomes", "inserts", "genomes_with_insert", "frame_breaking_inserts",
                     "genomes_with_frame_breaking_insert"], rows)

    # the calls themselves
    for name, ls, facts in (("gtdb", loci, ncbi), ("newer", newer_loci, None)):
        if not ls:
            continue
        if facts is None:
            facts = {r["accession"]: r for r in T(D / "_listing/ncbi_newer_raw.tsv")}
        cols = list(ls[0].keys())
        W(f"loci_{name}.tsv", cols + ["is_rep", "bioproject", "ncbi_source"],
          [[r[c] for c in cols] + [listing.get(r["genome"], {}).get("is_rep", ""),
                                   facts[r["genome"]]["bioproject"], facts[r["genome"]]["source"]]
           for r in ls])

    # insert lengths of the frame-breaking calls
    lens = sorted({int(r["insert"]) for r in loci + newer_loci if breaks(r)})
    W("insert_lengths.tsv", ["insert_letters", "gtdb_frame_breaking", "newer_frame_breaking"],
      [(n, sum(breaks(r) and int(r["insert"]) == n for r in loci),
        sum(breaks(r) and int(r["insert"]) == n for r in newer_loci)) for n in lens])

    # are the calls at contig ends, or in poorer assemblies?
    rows = []
    for name, ls, counts in (("GTDB", loci, T(D / "calls_gtdb/genome_counts.tsv")),
                             ("newer", newer_loci, T(D / "calls_newer/genome_counts.tsv") if newer_loci else [])):
        if not ls:
            continue
        fb = [r for r in ls if breaks(r)]
        car = {r["genome"] for r in fb}
        nc = sorted(int(g["contigs"]) for g in counts if g["genome"] in car)
        no = sorted(int(g["contigs"]) for g in counts if g["genome"] not in car)
        rows.append((name, len(fb), sum(int(r["to_contig_end"]) < 100 for r in fb),
                     sum(int(r["to_contig_end"]) < 600 for r in fb),
                     nc[len(nc) // 2], no[len(no) // 2]))
    W("contig_ends.tsv", ["set", "frame_breaking_inserts", "hairpin_within_100_letters_of_a_contig_end",
                          "within_600_letters", "median_contigs_carrier_genomes",
                          "median_contigs_other_genomes"], rows)

    # genes
    genes = {r["gene"]: r for r in T(D / "ref/htcc1062_prodigal.tsv")}
    decoys = [T(D / f"calls_gtdb_decoy{d}/loci.tsv") for d in (1, 2, 3)
              if (D / f"calls_gtdb_decoy{d}/loci.tsv").exists()]
    names = sorted({r["gene"] for r in loci + newer_loci})
    reps = {a for a in listing if listing[a]["is_rep"] == "1"}
    W("genes.tsv", ["gene", "start", "end", "strand", "amino_acids", "refseq_gene", "product",
                    "in_region", "gtdb_inserts", "gtdb_genomes", "gtdb_rep_inserts", "gtdb_frame_breaking",
                    "newer_inserts", "newer_genomes", "newer_frame_breaking", "decoy_inserts_3_runs"],
      [(g, genes[g]["start"], genes[g]["end"], genes[g]["strand"], genes[g]["aa"], genes[g]["refseq_gene"],
        genes[g]["refseq_product"], int(REGION[0] <= int(g[1:]) <= REGION[1]),
        sum(r["gene"] == g for r in loci), len({r["genome"] for r in loci if r["gene"] == g}),
        sum(r["gene"] == g and r["genome"] in reps for r in loci),
        sum(r["gene"] == g and breaks(r) for r in loci),
        sum(r["gene"] == g for r in newer_loci), len({r["genome"] for r in newer_loci if r["gene"] == g}),
        sum(r["gene"] == g and breaks(r) for r in newer_loci),
        sum(r["gene"] == g for dl in decoys for r in dl)) for g in names])

    # variants, real against the random-position control
    if decoys:
        base = T(D / "calls_gtdb/variants.tsv")
        dv = [T(D / f"calls_gtdb_decoy{d}/variants.tsv") for d in (1, 2, 3)]
        nv = T(D / "calls_newer/variants.tsv") if (D / "calls_newer/variants.tsv").exists() else None
        rv = T(D / "calls_gtdb_reps/variants.tsv")
        W("variants.tsv", ["variant", "gtdb_inserts", "gtdb_genomes", "gtdb_rep_inserts", "gtdb_rep_genomes",
                           "control1_inserts", "control2_inserts", "control3_inserts", "newer_inserts",
                           "newer_genomes"],
          [(b["variant"], b["inserts"], b["genomes_with_insert"], rv[i]["inserts"], rv[i]["genomes_with_insert"])
           + tuple(d[i]["inserts"] for d in dv)
           + ((nv[i]["inserts"], nv[i]["genomes_with_insert"]) if nv else ("", ""))
           for i, b in enumerate(base)])
        rows = [("real hairpins", len(loci), sum(breaks(r) for r in loci), sum(in_region(r) for r in loci),
                 sum(breaks(r) and in_region(r) for r in loci))]
        for i, dl in enumerate(decoys, 1):
            rows.append((f"random places, draw {i}", len(dl), sum(breaks(r) for r in dl),
                         sum(in_region(r) for r in dl), sum(breaks(r) and in_region(r) for r in dl)))
        W("control_random_places.tsv", ["positions", "inserts", "frame_breaking", "in_region_g0413_g0510",
                                        "frame_breaking_in_region"], rows)

    # the genomes the page lists
    scan_dir = D / "scan_gtdb"
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import call_loci
    rows = []
    TRX = "g0484"                                  # the thioredoxin-like gene
    for a in sorted(x for x in listing if listing[x]["page_named"] == "1" and listing[x]["role"] != "reference"):
        mine = [r for r in loci if r["genome"] == a]
        note = ""
        if not mine and (scan_dir / f"{a}.tsv").exists():
            best = pair = None
            for h in call_loci.read_scan(scan_dir / f"{a}.tsv")[1]:
                for s in h.singles:
                    c_end_faces = (s.side == "L") == (s.strand == 1)
                    missing = int(genes[TRX]["aa"]) - s.q_to if c_end_faces else s.q_from - 1
                    if s.prot == TRX and missing >= 15 and (best is None or s.bits > best[0]):
                        best = (s.bits, missing, h.stem, s.dist)
                for q in h.pairs:
                    if q.prot == TRX and 38 <= q.insert <= 60 and (pair is None or q.bits_l + q.bits_r > pair[0]):
                        pair = (q.bits_l + q.bits_r, q.bits_l, q.bits_r, q.insert, q.gap_aa, h.stem)
            if pair:
                note = (f"thioredoxin-like gene: hits on both sides of a {pair[5]}-pair hairpin "
                        f"({pair[1]:.1f} and {pair[2]:.1f} bits, insert {pair[3]}), {pair[4]} amino acids apart")
            elif best:
                note = (f"thioredoxin-like gene: a {best[0]:.1f}-bit hit ends {best[3]} letters from a "
                        f"{best[2]}-pair hairpin; the first {best[1]} amino acids of the protein have no hit "
                        f"on the other side")
        rows.append((a, listing[a]["role"], len(mine), ",".join(sorted({r["gene"] for r in mine})),
                     ",".join(r["insert"] for r in mine), ",".join(r["frame"] for r in mine), note))
    W("page_listed_genomes.tsv", ["genome", "page_role", "inserts", "genes", "insert_lengths", "frames",
                                  "if_none"], rows)


def controls():
    f = D / "planted/score.tsv"
    if f.exists():
        shutil.copy(f, R / "control_planted.tsv")
        print("  copied results/control_planted.tsv")
    if (D / "calls_at/loci.tsv").exists():
        at = T(D / "calls_at/loci.tsv")
        gc = T(D / "calls_at_gc50/loci.tsv")
        hp = hp50 = 0
        for f in (D / "scan_at").glob("*.tsv"):
            with open(f) as fh:
                for line in fh:
                    if line.startswith("H\t"):
                        p = line.split("\t")
                        hp += 1
                        hp50 += 2 * int(p[6]) >= int(p[5])
        low = [r for r in at if 2 * int(r["gc_pairs"]) < int(r["stem"])]
        high = [r for r in at if 2 * int(r["gc_pairs"]) >= int(r["stem"])]
        W("control_no_gc_filter.tsv", ["hairpins", "number", "inserts", "frame_breaking", "open",
                                       "in_region_g0413_g0510"],
          [("G-C share at least half (same genomes, main search)", "", len(gc), sum(breaks(r) for r in gc),
            sum(not breaks(r) for r in gc), sum(in_region(r) for r in gc)),
           ("G-C share at least half (search without the filter)", hp50, len(high),
            sum(breaks(r) for r in high), sum(not breaks(r) for r in high), sum(in_region(r) for r in high)),
           ("G-C share under half", hp - hp50, len(low), sum(breaks(r) for r in low),
            sum(not breaks(r) for r in low), sum(in_region(r) for r in low))])
    if (D / "calls_outside").exists():
        rows = []
        for grp in sorted(p.name for p in (D / "calls_outside").iterdir() if p.is_dir()):
            ls = T(D / f"calls_outside/{grp}/loci.tsv")
            gcount = T(D / f"calls_outside/{grp}/genome_counts.tsv")
            rows.append((grp, len(gcount), sum(int(g["hairpins_scanned"]) for g in gcount), len(ls),
                         len({r["genome"] for r in ls}), sum(breaks(r) for r in ls),
                         len({r["genome"] for r in ls if breaks(r)})))
            cols = list(ls[0].keys()) if ls else []
            if ls:
                W(f"loci_outside_{grp}.tsv", cols, [[r[c] for c in cols] for r in ls])
        W("control_outside.tsv", ["group", "genomes", "hairpins", "inserts", "genomes_with_insert",
                                  "frame_breaking_inserts", "genomes_with_frame_breaking_insert"], rows)


def hairpin_inside(r):
    """True when the hairpin lies inside the extra DNA (it may stick out by 3 letters at either end)."""
    x0, x1 = (int(v) for v in r["edge_range"].split("-"))
    hs, he, n = int(r["window_hairpin_start"]), int(r["window_hairpin_end"]), int(r["dna_insert"])
    # the extra DNA is letters x .. x + n - 1 for one x in x0 .. x1: that x must satisfy
    # x - 3 <= hs and he <= x + n - 1 + 3
    return max(x0, he - n - 2) <= min(x1, hs + 3)


def shown_insert(r):
    """True for a window where the DNA comparison itself shows an insert of
    38-60 letters that holds the hairpin."""
    return bool(r["dna_insert"]) and 38 <= int(r["dna_insert"]) <= 60 and hairpin_inside(r)


def dna_check():
    f = D / "bounds/all.inserts.tsv"
    if not f.exists():
        print("  (no DNA-level comparison yet)")
        return
    b = T(f)
    frames = {}
    for name in ("gtdb", "newer"):
        for r in T(D / f"calls_{name}/loci.tsv"):
            frames[(r["genome"], r["gene"], r["insert"])] = r["frame"]
    reps = {r["accession"] for r in T(D / "_listing/sar11_all.tsv") if r["is_rep"] == "1"}
    rows, found = [], []
    for name, letter in (("gtdb", "G"), ("newer", "N")):
        for cls in ("main", "main, frame-breaking", "main, open", "loose", "one-sided"):
            rs = [r for r in b if r["locus"][0] == letter and r["class"] == cls.split(",")[0]]
            if "," in cls:
                want = cls.endswith("open")
                rs = [r for r in rs if (frames.get((r["genome"], r["gene"], r["protein_insert"])) == "open") == want]
            withs = [r for r in rs if r["dna_insert"]]
            same = sum(1 for r in withs if r["protein_insert"] and int(r["protein_insert"]) == int(r["dna_insert"]))
            inside = [r for r in withs if hairpin_inside(r)]
            lens = [int(r["dna_insert"]) for r in inside]
            rows.append((name, cls, len(rs), len(withs), same if cls != "one-sided" else "", len(inside),
                         min(lens) if lens else "", max(lens) if lens else "",
                         sum(38 <= x <= 60 for x in lens), sum(x % 3 != 0 for x in lens)))
            if "," not in cls:
                found += [(name, r) for r in inside]
    W("dna_check.tsv", ["set", "class", "windows", "shorter_allele_in_another_genome",
                        "same_length_as_protein_estimate", "hairpin_inside_the_extra_dna",
                        "shortest", "longest", "of_38_to_60_letters", "length_not_a_multiple_of_3"], rows)
    cols = list(b[0].keys())
    W("dna_check_each.tsv", cols, [[r[c] for c in cols] for r in b])

    # the same under other limits on the share of differing letters (boundaries.py inserts)
    rows = []
    for limit in ("0.10", "0.15", "0.20"):
        f2 = D / f"bounds/all_{limit}.inserts.tsv"
        if not f2.exists():
            continue
        for name, letter in (("gtdb", "G"), ("newer", "N")):
            bb = [r for r in T(f2) if r["locus"][0] == letter]
            fbm = [r for r in bb if r["class"] == "main"
                   and frames[(r["genome"], r["gene"], r["protein_insert"])] != "open"]
            op = [r for r in bb if r["class"] == "main"
                  and frames[(r["genome"], r["gene"], r["protein_insert"])] == "open"]
            withs = [r for r in fbm if r["dna_insert"]]
            rows.append((limit, name, len(fbm), len(withs),
                         sum(r["dna_insert"] == r["protein_insert"] for r in withs),
                         sum(hairpin_inside(r) for r in withs), sum(bool(r["dna_insert"]) for r in op), len(op),
                         sum(shown_insert(r) for r in bb if r["class"] != "main")))
    if rows:
        W("dna_check_limits.tsv", ["mismatch_limit", "set", "frame_breaking_main_calls",
                                   "shorter_allele_in_another_genome", "same_length_as_protein_estimate",
                                   "hairpin_inside_the_extra_dna", "open_main_calls_with_a_shorter_allele",
                                   "open_main_calls", "further_windows_with_a_38_60_letter_insert"], rows)

    # every window, of any class, where the DNA comparison itself shows a hairpin-holding insert
    rows = []
    for name in ("gtdb", "gtdb representatives", "newer"):
        rs = [r for n, r in found if n == name.split()[0] and (name != "gtdb representatives" or r["genome"] in reps)]
        for lo, hi in ((38, 60), (20, 130)):
            sel = [r for r in rs if lo <= int(r["dna_insert"]) <= hi]
            rows.append((name, f"{lo}-{hi}", len(sel), len({r["genome"] for r in sel}),
                         sum(r["class"] == "main" for r in sel), sum(r["class"] == "loose" for r in sel),
                         sum(r["class"] == "one-sided" for r in sel),
                         sum(int(r["dna_insert"]) % 3 != 0 for r in sel)))
    W("dna_found.tsv", ["set", "insert_letters", "inserts", "genomes", "from_main_calls", "from_loose_calls",
                        "from_one_sided_hits", "length_not_a_multiple_of_3"], rows)
    by = Counter((n, r["gene"], r["class"]) for n, r in found if 20 <= int(r["dna_insert"]) <= 130)
    genes = {r["gene"]: r for r in T(D / "ref/htcc1062_prodigal.tsv")}
    W("dna_found_by_gene.tsv", ["set", "gene", "product", "class", "inserts"],
      [(n, g, genes[g]["refseq_product"], c, v) for (n, g, c), v in sorted(by.items())])


def reads():
    f = D / "reads/counts.reads.tsv"
    if not f.exists():
        print("  (no read counts yet)")
        return
    rs = T(f)
    # A read can only show "insert kept" against "insert gone" where there is an insert.
    # counted loci: calls of the main search, and further windows where the DNA comparison shows one
    shown = {r["locus"] for r in T(D / "bounds/all.inserts.tsv") if shown_insert(r)}
    for r in rs:
        r["locus_group"] = ("main" if r["class"] == "main" else
                            "further, insert shown" if r["locus"] in shown else "no insert shown")
        r["insert_shown_by_dna"] = int(r["locus"] in shown)
    runs = T(D / "_listing/read_runs.tsv")
    done = {r["run"] for r in T(D / "reads/hits/stream_log.tsv") if r["md5_ok"] == "1"}
    role = {r["run_accession"]: r["role"] for r in runs}
    study = {r["run_accession"]: r["secondary_study_accession"] for r in runs}

    def keep(r, mm=1, flank=30, ins_mm=3):
        return (int(r["left_len"]) >= flank and int(r["right_len"]) >= flank
                and int(r["mm_left"]) <= mm and int(r["mm_right"]) <= mm and int(r["mm_insert"]) <= ins_mm)

    def chances(r, flank):
        """Number of places a read of this length could sit and still count."""
        return int(r["read_len"]) - int(r["middle"]) - 2 * flank + 1

    rows = []
    for label, mm, flank in (("main: 30 letters each side, at most 1 mismatch per side", 1, 30),
                             ("no mismatch", 0, 30), ("at most 2 mismatches per side", 2, 30),
                             ("at most 3 mismatches per side", 3, 30),
                             ("24 letters each side", 1, 24), ("40 letters each side", 1, 40)):
        for ro in ("rna", "dna"):
            for cls in ("counted", "main", "further, insert shown", "no insert shown"):
                sel = [r for r in rs if r["role"] == ro and keep(r, mm, flank)
                       and (r["locus_group"] == cls or (cls == "counted" and r["locus_group"] != "no insert shown"))]
                ret = sum(r["kind"] == "retained" for r in sel)
                rem = sum(r["kind"] == "removed" for r in sel)
                # corrected: each read counts 1 / (its number of chances)
                wret = sum(1 / chances(r, flank) for r in sel if r["kind"] == "retained")
                wrem = sum(1 / chances(r, flank) for r in sel if r["kind"] == "removed")
                rows.append((label, ro, cls, ret, rem, f"{100 * ret / (ret + rem):.1f}" if ret + rem else "",
                             f"{100 * wret / (wret + wrem):.1f}" if ret + rem else "",
                             len({r["run"] for r in sel}), len({r["locus"] for r in sel}),
                             len({(r["run"], r["read"]) for r in sel})))
    W("reads_summary.tsv", ["rule", "library", "loci", "retained", "removed", "percent_retained",
                            "percent_retained_corrected", "runs_with_reads", "loci_with_reads",
                            "read_pairs"], rows)
    main = [r for r in rs if keep(r) and r["locus_group"] != "no insert shown"]
    W("reads_by_run.tsv", ["run", "study", "library", "retained", "removed"],
      [(run, study[run], role[run], sum(r["run"] == run and r["kind"] == "retained" for r in main),
        sum(r["run"] == run and r["kind"] == "removed" for r in main))
       for run in sorted(done, key=lambda x: (role[x], x))])
    by = defaultdict(Counter)
    for r in main:
        by[(r["gene"], r["locus_group"], r["role"])][r["kind"]] += 1
    W("reads_by_gene.tsv", ["gene", "loci", "library", "retained", "removed"],
      [(g, c, ro, v["retained"], v["removed"]) for (g, c, ro), v in sorted(by.items())])
    st = Counter((r["role"], r["file"], r["read_direction"]) for r in main if r["kind"] == "retained")
    W("reads_strand.tsv", ["library", "read_file", "direction_relative_to_gene", "retained_reads"],
      [(ro, f, d, n) for (ro, f, d), n in sorted(st.items())])
    cols = list(rs[0].keys())
    W("reads_each.tsv", cols, [[r[c] for c in cols] for r in rs])

    it = T(D / "reads/counts.introns.tsv")
    rows = []
    for ro in ("rna", "dna"):
        sel = [r for r in it if r["role"] == ro]
        per = defaultdict(lambda: [0, 0, 0])
        for r in sel:
            per[r["intron"]][0] += int(r["spliced"])
            per[r["intron"]][1] += int(r["unspliced5"])
            per[r["intron"]][2] += int(r["unspliced3"])
        sp = sum(v[0] for v in per.values())
        u5 = sum(v[1] for v in per.values())
        u3 = sum(v[2] for v in per.values())
        un = (u5 + u3) / 2                      # an unspliced RNA shows two junctions, a spliced one only one
        ten = {k: v for k, v in per.items() if v[0] + (v[1] + v[2]) / 2 >= 10}
        rows.append((ro, len(per), sp, u5, u3, f"{100 * un / (sp + un):.1f}" if sp + un else "",
                     len(ten), sum(v[0] > (v[1] + v[2]) / 2 for v in ten.values())))
    W("splicing_control.tsv", ["library", "introns_seen", "spliced_reads", "unspliced_reads_5_end",
                               "unspliced_reads_3_end", "percent_unspliced", "introns_with_10_reads",
                               "of_them_mostly_spliced"], rows)
    st = Counter()
    for r in it:
        if r["role"] == "rna":
            st[(r["file"], r["read_direction"])] += int(r["spliced"])
    W("splicing_strand.tsv", ["read_file", "direction_relative_to_gene", "spliced_reads"],
      [(f, d, n) for (f, d), n in sorted(st.items())])


def alleles():
    rows = []
    for f in sorted((D / "alleles").glob("*.compare.tsv")):
        for r in T(f):
            rows.append([f.name.replace(".compare.tsv", "")] + list(r.values()))
            header = ["set"] + list(r.keys())
    if rows:
        W("alleles.tsv", header, rows)
    # the carrier genomes: is the gene whole once the insert is cut out, and is there a second, whole copy?
    windows = T(D / "loci/all.windows.tsv")
    out = []
    for name, gene in (("infA", "g0475"), ("infA_core", "g0475"), ("trx", "g0484"), ("trx_core", "g0484")):
        f = D / f"alleles/{name}.alleles.tsv"
        if not f.exists():
            continue
        al = T(f)
        carriers = {w["genome"] for w in windows if w["gene"] == gene and w["class"] == "main"}
        cut = [r for r in al if r["class"] == "interrupted"]
        whole = [r for r in al if r["class"] == "intact"]
        out.append((name, gene, len(carriers), len({r["genome"] for r in cut} & carriers),
                    sum(r["internal_stops"] != "0" for r in cut),
                    len({r["genome"] for r in whole} & carriers),
                    len({r["genome"] for r in whole} - carriers), len(whole),
                    sum(r["internal_stops"] != "0" for r in whole),
                    ",".join(f"{k}:{v}" for k, v in sorted(Counter(r["insert"] for r in cut).items()))))
    if out:
        W("alleles_carriers.tsv", ["set", "gene", "genomes_with_a_main_call_in_the_gene",
                                   "of_them_gene_whole_once_the_insert_is_cut_out", "of_those_with_a_stop_codon",
                                   "of_them_with_a_second_whole_copy", "other_genomes_with_a_whole_copy",
                                   "whole_copies_in_all", "whole_copies_with_a_stop_codon",
                                   "insert_letters_of_the_cut_alleles"], out)


SPLIT_GENES = "g0413,g0446,g0454,g0458,g0475,g0482,g0483,g0484,g0492,g0500,g0510,g0824,g1286".split(",")


PAIR = {"A": "T", "T": "A", "G": "C", "C": "G"}


def best_stem(seq, min_loop=3, max_span=60):
    """(pairs, G-C pairs) of the longest perfectly paired stem in seq; of
    stems of equal length the one with more G-C pairs. Brute force."""
    seq = seq.upper()
    best = (0, 0)
    for i in range(len(seq)):
        for j in range(i + min_loop + 1, min(len(seq), i + max_span)):
            pairs = gc = 0
            while (i - pairs >= 0 and j + pairs < len(seq) and (j + pairs) - (i - pairs) + 1 <= max_span
                   and PAIR.get(seq[i - pairs]) == seq[j + pairs]):
                gc += seq[i - pairs] in "GC"
                pairs += 1
            best = max(best, (pairs, gc))
    return best


def hairpin_free():
    """The search without a hairpin (split_scan.py) against the main calls."""
    reps = {r["accession"] for r in T(D / "_listing/sar11_all.tsv") if r["is_rep"] == "1"}
    rows, each = [], []
    for name in ("gtdb", "newer"):
        f = D / f"split/{name}.tsv"
        if not f.exists():
            print(f"  (no hairpin-free search of {name})")
            continue
        with open(f, newline="", encoding="utf-8") as fh:
            searched = int(fh.readline().split("\t")[1])
            calls = list(csv.DictReader(fh, delimiter="\t"))
        main = [m for m in T(D / f"calls_{name}/loci.tsv") if m["gene"] in SPLIT_GENES]

        def same_place(m, c):
            return (m["genome"] == c["genome"] and m["contig"] == c["contig"] and m["gene"] == c["gene"]
                    and abs(int(m["hairpin_start"]) - int(c["between_start"])) <= 150)

        for c in calls:
            c["set"] = name
            c["main_call"] = int(any(same_place(m, c) for m in main))
            c["min_bits"] = min(float(c["bits_first"]), float(c["bits_second"]))
            if 38 <= int(c["insert"]) <= 60:
                c["longest_perfect_stem"], c["its_gc_pairs"] = best_stem(c["sequence"])
                each.append(c)
        for label, keep in ((name, lambda g: True), (name + " representatives", lambda g: g in reps)):
            if label == "newer representatives":
                continue
            mine = [m for m in main if keep(m["genome"])]
            for bits in (20, 30):
                sel = places([c for c in calls if keep(c["genome"]) and 38 <= int(c["insert"]) <= 60
                              and c["min_bits"] >= bits])
                extra = [c for c in sel if not c["main_call"]]
                rows.append((label, searched if label == name else len(reps), "38-60", bits, len(sel),
                             len({c["genome"] for c in sel}), len(sel) - len(extra), len(extra),
                             sum(c["frame"] == "shift" for c in extra), sum(c["frame"] == "stop" for c in extra),
                             sum(c["frame"] == "open" for c in extra),
                             sum(int(c["longest_stem"]) >= 9 for c in extra),
                             len(mine), sum(any(same_place(m, c) for c in calls) for m in mine)))
    if rows:
        W("hairpin_free.tsv", ["set", "genomes", "insert_letters", "both_matches_at_least_bits", "places",
                               "genomes_with_one", "also_a_main_call", "extra", "extra_shift", "extra_stop",
                               "extra_open", "extra_with_a_9_pair_gc_rich_stem", "main_calls_in_these_genes",
                               "of_them_found_again"], rows)
        cols = list(each[0].keys())
        W("hairpin_free_pairs.tsv", cols, [[c[k] for k in cols] for c in each])


def places(calls):
    """One call per place: pairs of hits whose stretches between the hits
    overlap (same genome, contig, gene and strand) show the same extra DNA;
    of each such group the pair with the highest summed score is kept, and
    the group counts as a main call when any of its pairs is at one."""
    groups = defaultdict(list)
    for c in calls:
        groups[(c["genome"], c["contig"], c["gene"], c["strand"])].append(c)
    out = []
    for _, cs in sorted(groups.items()):
        cs.sort(key=lambda c: (int(c["between_start"]), int(c["between_end"])))
        cluster, reach = [], None
        for c in cs + [None]:
            if c is not None and (reach is None or int(c["between_start"]) <= reach):
                cluster.append(c)
                reach = max(reach or 0, int(c["between_end"]))
                continue
            top = dict(max(cluster, key=lambda x: (float(x["bits_first"]) + float(x["bits_second"]),
                                                   -int(x["between_start"]))))
            top["main_call"] = int(any(x["main_call"] for x in cluster))
            out.append(top)
            if c is not None:
                cluster, reach = [c], int(c["between_end"])
    return out


def logan():
    f = D / "calls_logan/loci.tsv"
    if not f.exists():
        print("  (no contig check)")
        return
    ls = T(f)
    log = {r["run"]: r for r in T(D / "_listing/logan_log.tsv")}
    study = {r["run_accession"]: r["secondary_study_accession"] for r in T(D / "_listing/logan_runs.tsv")}
    rows = []
    for run in sorted(log):
        mine = [r for r in ls if r["genome"] == "LOGAN_" + run]
        rows.append((run, study[run], log[run]["bytes_read"], log[run]["contigs_kept"], len(mine),
                     sum(breaks(r) for r in mine), ",".join(sorted({r["gene"] for r in mine})),
                     ",".join(r["insert"] for r in mine)))
    W("contig_check.tsv", ["run", "study", "bytes_read", "contigs_kept", "inserts", "frame_breaking", "genes",
                           "insert_lengths"], rows)


def second():
    f = D / "second/loci.tsv"
    if not f.exists():
        print("  (no second implementation output)")
        return
    a = {(r["genome"], r["contig"], r["hairpin_start"], r["hairpin_end"]): r for r in T(D / "calls_gtdb/loci.tsv")}
    b = {(r["genome"], r["contig"], r["hairpin_start"], r["hairpin_end"]): r for r in T(f)}
    same = [k for k in a if k in b]
    agree = sum(a[k]["gene"] == b[k]["protein"] and a[k]["insert"] == b[k]["insert"]
                and a[k]["frame"] == b[k]["frame"] and a[k]["stem"] == b[k]["stem"]
                and a[k]["gc_pairs"] == b[k]["gc"] for k in same)
    W("second_implementation.tsv", ["quantity", "value"],
      [("inserts, main code", len(a)), ("inserts, second code", len(b)), ("same hairpin in both", len(same)),
       ("of them same gene, insert length, stem, G-C pairs and frame label", agree),
       ("only in main code", len(a) - len(same)), ("only in second code", len(b) - len(same))])
    for k in sorted(set(a) ^ set(b)):
        print("   differs:", k, "main" if k in a else "second")


def main():
    for part in (survey, controls, dna_check, hairpin_free, reads, alleles, logan, second):
        print(part.__name__)
        part()


if __name__ == "__main__":
    main()
