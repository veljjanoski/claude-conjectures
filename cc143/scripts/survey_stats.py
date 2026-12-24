"""Tables of the genome survey, from the outputs of classify.py and planted.py.

Writes to OUT_DIR:
  survey_readings.tsv   permuted / ordinary / not detected per profile, reading
                        and group (asgard, other, named)
  survey_lineages.tsv   the main result per Asgard class and order, and per
                        phylum of the other archaea
  survey_checks.tsv     checks on the permuted calls: contig ends, neighbours,
                        genome quality, assembly level, GTDB's own 5S count
  survey_breaks.tsv     where the permuted genes begin (profile position)
  survey_profiles.tsv   genome by genome: do the three profiles agree
  survey_near.tsv       loci outside Asgard that come closest to a permuted call
  planted_summary.tsv   the known-answer control per construct and group
  planted_lineages.tsv  the same per class (Asgard) or phylum (others) for the
                        constructs that matter most

Usage:
    python -I survey_stats.py CALLS_DIR OUT_DIR MAIN_PROFILE PLANTED.tsv [PLANTED2.tsv ...]
CALLS_DIR holds <profile>.genomes.tsv, <profile>.loci.tsv and
<profile>.summary.tsv for every profile.
"""
import csv
import glob
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, header, rows):
    with open(path, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(v) for v in row) + "\n")


def is_perm(call):
    return call in ("permuted", "both")


def tally(calls):
    c = Counter(calls)
    perm = c["permuted"] + c["both"]
    return {"genomes": sum(c.values()), "detected": perm + c["ordinary"], "permuted": perm,
            "both": c["both"], "ordinary": c["ordinary"], "not_detected": c["not_detected"]}


def median(values):
    values = [v for v in values if v is not None]
    return round(statistics.median(values), 2) if values else ""


def num(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def main():
    calls_dir, out, main_profile = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    planted_paths = sys.argv[4:]
    out.mkdir(parents=True, exist_ok=True)
    profiles = sorted(Path(p).name[:-len(".genomes.tsv")]
                      for p in glob.glob(str(calls_dir / "*.genomes.tsv")))
    genomes = {p: read_tsv(calls_dir / f"{p}.genomes.tsv") for p in profiles}
    main = genomes[main_profile]
    for p in profiles:
        failed = [r["accession"] for r in genomes[p] if r["status"] != "ok"]
        if failed:
            raise SystemExit(f"{p}: {len(failed)} genomes were not searched, e.g. {failed[:3]}")
    readings = sorted({r["reading"] for r in read_tsv(calls_dir / f"{main_profile}.summary.tsv")},
                      key=list(main[0]).index)

    # --- readings per profile and group
    rows = []
    for p in profiles:
        for reading in readings:
            for group in ("asgard", "other", "named"):
                t = tally(r[reading] for r in genomes[p] if r["group"] == group)
                if t["genomes"]:
                    rows.append([p, reading, group, t["genomes"], t["detected"], t["permuted"],
                                 t["both"], t["ordinary"], t["not_detected"]])
    write(out / "survey_readings.tsv",
          ["profile", "reading", "group", "genomes", "detected", "permuted", "of_them_both",
           "ordinary_only", "not_detected"], rows)

    # --- lineages (main profile, main reading)
    rows = []
    keys = [("asgard", ("class",)), ("asgard", ("class", "order")), ("asgard", ("family",)),
            ("other", ("phylum",))]
    for group, ranks in keys:
        groups = defaultdict(list)
        for r in main:
            if r["group"] == group:
                groups[tuple(r[k] for k in ranks)].append(r["main"])
        for key in sorted(groups):
            t = tally(groups[key])
            rows.append([group, "+".join(ranks), " / ".join(key), t["genomes"], t["detected"],
                         t["permuted"], t["both"], t["ordinary"], t["not_detected"]])
    write(out / "survey_lineages.tsv",
          ["group", "rank", "lineage", "genomes", "detected", "permuted", "of_them_both",
           "ordinary_only", "not_detected"], rows)

    # --- checks on the permuted calls
    rows = []
    asg = [r for r in main if r["group"] == "asgard"]
    perm = [r for r in asg if is_perm(r["main"])]
    rows.append(["permuted Asgard genomes", len(perm), ""])
    rows.append(["  every permuted locus within 10 letters of a contig end or gap", sum(
        1 for r in perm if "edge" in r["permuted_flags"].split(",")), ""])
    rows.append(["  every permuted locus has another 5S-like hit within 60 letters", sum(
        1 for r in perm if "neighbour" in r["permuted_flags"].split(",")), ""])
    rows.append(["  with more than one permuted locus", sum(
        1 for r in perm if int(r["permuted_loci"]) > 1), ""])
    clean = [r for r in asg if is_perm(r["main"]) and "edge" not in r["permuted_flags"].split(",")]
    rows.append(["permuted Asgard genomes with a permuted locus away from contig ends and gaps",
                 len(clean), ""])
    for label, sel in (("permuted", lambda r: is_perm(r["main"])),
                       ("ordinary only", lambda r: r["main"] == "ordinary"),
                       ("not detected", lambda r: r["main"] == "not_detected")):
        part = [r for r in asg if sel(r)]
        rows.append([f"Asgard, {label}: genomes", len(part), ""])
        rows.append([f"Asgard, {label}: median completeness (CheckM2, %)",
                     median(num(r["checkm2_completeness"]) for r in part), ""])
        rows.append([f"Asgard, {label}: median contamination (CheckM2, %)",
                     median(num(r["checkm2_contamination"]) for r in part), ""])
        rows.append([f"Asgard, {label}: median number of contigs",
                     median(num(r["contig_count"]) for r in part), ""])
    for cut_name, keep in (("completeness at least 90% and contamination at most 5%",
                            lambda r: num(r["checkm2_completeness"]) is not None
                            and num(r["checkm2_contamination"]) is not None
                            and num(r["checkm2_completeness"]) >= 90
                            and num(r["checkm2_contamination"]) <= 5),
                           ("contamination above 5%",
                            lambda r: (num(r["checkm2_contamination"]) or 0) > 5),
                           ("at most 20 contigs", lambda r: (num(r["contig_count"]) or 1e9) <= 20)):
        t = tally(r["main"] for r in asg if keep(r))
        rows.append([f"Asgard, {cut_name}: permuted of detected", t["permuted"],
                     f"of {t['detected']} ({t['genomes']} genomes)"])
    for level in sorted({r["ncbi_assembly_level"] for r in asg}):
        t = tally(r["main"] for r in asg if r["ncbi_assembly_level"] == level)
        rows.append([f"Asgard, assembly level {level}: permuted of detected", t["permuted"],
                     f"of {t['detected']} ({t['genomes']} genomes)"])
    for group in ("asgard", "other"):
        part = [r for r in main if r["group"] == group]
        for label, sel in (("GTDB lists a 5S gene", lambda r: r["lsu_5s_count"] not in ("0", "", "none")),
                           ("GTDB lists no 5S gene", lambda r: r["lsu_5s_count"] in ("0", "", "none"))):
            t = tally(r["main"] for r in part if sel(r))
            rows.append([f"{group}, {label}: genomes", t["genomes"],
                         f"permuted {t['permuted']}, ordinary only {t['ordinary']}, "
                         f"not detected {t['not_detected']}"])
    loci = read_tsv(calls_dir / f"{main_profile}.loci.tsv")
    ploci = [x for x in loci if x["call"] == "permuted" and x["group"] == "asgard"]
    rows.append(["permuted loci in Asgard genomes", len(ploci), ""])
    rows.append(["  flagged edge", sum(1 for x in ploci if "edge" in x["flags"]), ""])
    rows.append(["  flagged neighbour", sum(1 for x in ploci if "neighbour" in x["flags"]), ""])
    rows.append(["  joined from two pieces", sum(1 for x in ploci if int(x["n_pieces"]) > 1), ""])
    rows.append(["  median length (letters)", median(num(x["length"]) for x in ploci), ""])
    rows.append(["  median score (bits)", median(num(x["bits"]) for x in ploci), ""])
    rows.append(["  median letters to the nearer contig end", median(
        min(num(x["room_before"]), num(x["room_after"])) for x in ploci), ""])
    oloci = [x for x in loci if x["call"] == "ordinary" and x["group"] == "asgard"
             and float(x["evalue"]) <= 0.05 and int(x["covered"]) >= 100]
    rows.append(["near-complete ordinary loci in Asgard genomes", len(oloci), ""])
    rows.append(["  median letters to the nearer contig end", median(
        min(num(x["room_before"]), num(x["room_after"])) for x in oloci), ""])
    rows.append(["  flagged edge", sum(1 for x in oloci if "edge" in x["flags"]), ""])
    for call in ("low", "tandem"):
        for group in ("asgard", "other"):
            rows.append([f"loci called '{call}' in {group} genomes",
                         sum(1 for x in loci if x["call"] == call and x["group"] == group), ""])
    write(out / "survey_checks.tsv", ["check", "value", "note"], rows)

    # --- where the permuted genes begin
    by_class = defaultdict(Counter)
    for x in ploci:
        by_class[x["class"]][int(x["first"])] += 1
        by_class["all"][int(x["first"])] += 1
    rows = []
    for cls in sorted(by_class):
        for first in sorted(by_class[cls]):
            rows.append([cls, first, by_class[cls][first]])
    write(out / "survey_breaks.tsv", ["class", "first_profile_position", "loci"], rows)

    # --- agreement between profiles
    by_acc = {p: {r["accession"]: r for r in genomes[p]} for p in profiles}
    combos = Counter()
    for r in main:
        combos[(r["group"],) + tuple(by_acc[p][r["accession"]]["main"] for p in profiles)] += 1
    write(out / "survey_profiles.tsv", ["group"] + profiles + ["genomes"],
          [list(k) + [n] for k, n in sorted(combos.items())])

    # --- nearest things to a permuted call outside Asgard
    rows = []
    for p in profiles:
        for x in read_tsv(calls_dir / f"{p}.loci.tsv"):
            if x["group"] != "other":
                continue
            crossing = int(x["a"]) >= 8 and int(x["d"]) >= 8
            if x["call"] in ("permuted", "low", "tandem") or (crossing and float(x["evalue"]) <= 1):
                rows.append([p, x["accession"], x["contig"], x["start"], x["end"], x["bits"],
                             x["evalue"], x["first"], x["last"], x["a"], x["b"], x["c5"],
                             x["repeat"], x["call"], x["flags"]])
    write(out / "survey_near.tsv",
          ["profile", "accession", "contig", "start", "end", "bits", "evalue", "first", "last",
           "a", "b", "c5", "repeat", "call", "flags"], rows)

    # --- planted control
    info = {r["accession"]: r for r in main}
    summary, lineages = [], []
    for path in planted_paths:
        tag = Path(path).stem
        table = defaultdict(Counter)
        lin = defaultdict(Counter)
        for r in read_tsv(path):
            g = info.get(r["accession"])
            if g is None or r["construct"] == "-":
                continue
            table[(g["group"], r["construct"])][r["result"]] += 1
            key = g["class"] if g["group"] == "asgard" else g["phylum"]
            lin[(g["group"], key, r["construct"])]["permuted" if r["result"] == "permuted"
                                                   else "not_permuted"] += 1
        for (group, construct), c in sorted(table.items()):
            total = sum(c.values())
            rest = ", ".join(f"{k} {v}" for k, v in sorted(c.items()) if k != "permuted")
            summary.append([tag, group, construct, total, c["permuted"],
                            f"{100 * c['permuted'] / total:.1f}", rest])
        for (group, key, construct), c in sorted(lin.items()):
            if construct in ("perm30", "perm47", "perm65", "as_found", "unpermuted", "tandem0"):
                lineages.append([tag, group, key, construct, sum(c.values()), c["permuted"]])
    write(out / "planted_summary.tsv",
          ["run", "group", "construct", "genomes", "called_permuted", "percent", "other_results"],
          summary)
    write(out / "planted_lineages.tsv",
          ["run", "group", "lineage", "construct", "genomes", "called_permuted"], lineages)
    t = tally(r["main"] for r in asg)
    o = tally(r["main"] for r in main if r["group"] == "other")
    print(f"{main_profile}: Asgard {t['permuted']} of {t['detected']} permuted; "
          f"others {o['permuted']} of {o['detected']}")


if __name__ == "__main__":
    main()
