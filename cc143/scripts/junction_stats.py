"""Count jumps, circles and the page's three-site test from the read tables of
junctions.py.

Terms (positions are 0-based on the RNA-sense strand of a target region):
  back-jump    a read whose second part lies upstream of its first part:
               "donor>acceptor", donor = position after the last letter of the
               first part, acceptor = first letter of the second part.
  circle       for a 5S gene, the most common back-jump from near the gene's
               end to near its own start; the circle is ref[acceptor:donor].
  sense read   the second read of a pair when it lies in the RNA's sense (the
               libraries are stranded: read 2 is sense, read 1 antisense).

Writes to OUT_DIR:
  rna_run_counts.tsv  per run: read pairs in the archive, read, kept, checksums
  rna_regions.tsv   reads and read pairs per run and region, strandedness
  rna_jumps.tsv     every jump of more than SMALL letters seen at least twice
  rna_circles.tsv   per permuted 5S gene: the circle, and how many junction
                    reads join a gene's end to its own start, to the other
                    gene, or remove the circle from the transcript. These
                    counts take every read (read 1 and read 2 of a pair each
                    count); a gene without an end-to-start junction gets a
                    row that says so
  rna_sites.tsv     per permuted 5S gene: sense reads that cross the junction,
                    the GAA bulge and the closing loop; reads that start at
                    the ordinary 5' end; reads longer than one turn; the
                    page's two cutoffs. A read is counted for the gene whose
                    circle it covers most; a read that covers two circles
                    equally is counted for neither
  rna_site_variants.tsv  the same test with other margins and other
                    stretches of 2 million read pairs
  rna_other_gene.tsv  reads that go from the end of one permuted gene to the
                    start of the other: how many have letters that tell the
                    two genes apart, how far they follow the other gene, and
                    how many come back to the first gene
  rna_controls.tsv  ordinary RNAs: reads reaching the 3' end, and how many of
                    them continue into the RNA's own start. Copies of a 5S
                    gene in one genome also get a pooled row: reads of
                    identical copies cannot be told apart and are laid on
                    the first copy

Usage:
    python -I junction_stats.py RNA_DIR TARGETS.tsv PROFILE_x2.hmm OUT_DIR
RNA_DIR holds RUN.reads.tsv.gz, RUN.regions.tsv and RUN.filter.json. A run
whose filter.json does not show a complete run with matching checksums and
read count is refused.
"""
import csv
import glob
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fives  # noqa: E402

SMALL = 5            # jumps of up to this many letters are indels, not junctions
END_WINDOW = 15      # the page: "within 15 nucleotides of either end"
MARGIN = 12          # letters a read needs on each side of a site to "cross" it
FIRST_PAIRS = 2000000   # the page: "In 2 million read pairs"
MIN_IN_GENE = 25     # aligned letters inside a circle for a read to count for the gene
GAA_POSITION = 50    # profile position inside the "GAA" of helix III (g49 A50 A51)
MIN_RATIO = 0.25     # page: lowest site count at least a quarter of the highest
MAX_START_SHARE = 0.2   # page: at most a fifth of reads start at the ordinary 5' end
MAX_JOINED = 0.02    # page: under 2% joining in the methanogen's 5S
L = 120


def parse_segments(text):
    out = []
    for part in text.split(";"):
        span, rest = part.split("@")
        r0, r1 = span.split("-")
        out.append((int(r0), int(r1), int(rest.split("/")[0])))
    return out


def parse_jumps(text):
    """[(donor, acceptor, slack) or None, ...] between neighbouring segments."""
    out = []
    for part in text.split(";") if text else []:
        if part == "skip":
            out.append(None)
        else:
            donor, rest = part.split(">")
            acceptor, slack = rest.split("~")
            out.append((int(donor), int(acceptor), int(slack)))
    return out


def read_rows(path):
    with gzip.open(path, "rt", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            r["pair"] = int(r["pair"])
            r["segs"] = parse_segments(r["segments"])
            r["jumps_"] = parse_jumps(r["jumps"])
            r["sense"] = r["mate"] == "2" and r["orientation"] == "+"
            yield r


def big_jumps(row):
    """Jumps of more than SMALL letters: (donor, acceptor, letters before,
    letters after), where the last two are the lengths of the two segments."""
    out = []
    for i, j in enumerate(row["jumps_"]):
        if j is None or abs(j[0] - j[1]) <= SMALL:
            continue
        before = row["segs"][i][1] - row["segs"][i][0]
        after = row["segs"][i + 1][1] - row["segs"][i + 1][0]
        out.append((j[0], j[1], before, after))
    return out


def find_circle(jump_counts, gene_start, gene_end, reach=40):
    """Most common back-jump from near the end of a gene to near its start."""
    cand = {(d, a): n for (d, a), n in jump_counts.items()
            if d - a > SMALL and abs(d - gene_end) <= reach and abs(a - gene_start) <= reach}
    if not cand:
        return None
    (d, a), n = max(cand.items(), key=lambda kv: (kv[1], -kv[0][0]))
    return {"donor": d, "acceptor": a, "length": d - a, "reads": n}


def near(x, y, window=END_WINDOW):
    return abs(x - y) <= window


def junction_kind(donor, acceptor, circles):
    """Name a jump relative to the circles [(gene, acceptor b, donor e), ...]:
    'self:G'      end of G to its own start
    'other:G>H'   end of G to the start of another gene H
    'removed:G'   the letters before G's circle joined to the letters after it
    'end_elsewhere:G'       end of G to a place that is no gene start
    'elsewhere_to_start:G'  a place that is no gene end to the start of G
    'unplaced'    anything else."""
    for g, b, e in circles:
        if near(donor, e) and near(acceptor, b):
            return f"self:{g}"
    for g, b, e in circles:
        for h, b2, e2 in circles:
            if g != h and near(donor, e) and near(acceptor, b2):
                return f"other:{g}>{h}"
    for g, b, e in circles:
        if near(donor, b) and near(acceptor, e):
            return f"removed:{g}"
    for g, b, e in circles:
        if near(donor, e):
            return f"end_elsewhere:{g}"
    for g, b, e in circles:
        if near(acceptor, b):
            return f"elsewhere_to_start:{g}"
    return "unplaced"


def letters_inside(segs, lo, hi):
    return sum(max(0, min(j + (r1 - r0), hi) - max(j, lo)) for r0, r1, j in segs)


def crosses(segs, site, margin=MARGIN):
    """True if the read runs through the site (the boundary before ref
    position `site`) inside one segment and has at least `margin` lined-up
    letters on each side of it. Letters of the read's other segments count
    too: on a circle, a read that comes in over the junction and then passes
    the site is one continuous copy of the RNA."""
    total = sum(r1 - r0 for r0, r1, _ in segs)
    done = 0
    for r0, r1, j in segs:
        n = r1 - r0
        if j < site < j + n:
            before = done + (site - j)
            if before >= margin and total - before >= margin:
                return True
        done += n
    return False


def junction_margins(row):
    """For every big jump of a read: (donor, acceptor, lined-up letters of
    the read before the jump, after the jump). Letters that fit on either
    side of the jump (the same letters follow the donor and precede the
    acceptor) are counted on neither side."""
    segs = row["segs"]
    lens = [r1 - r0 for r0, r1, _ in segs]
    out = []
    for i, j in enumerate(row["jumps_"]):
        if j is None or abs(j[0] - j[1]) <= SMALL:
            continue
        donor, acceptor, slack = j
        # the segment may end up to `slack` letters past the named donor
        past = max(0, min(slack, segs[i][2] + lens[i] - donor))
        out.append((donor, acceptor, sum(lens[:i + 1]) - past,
                    sum(lens[i + 1:]) - (slack - past)))
    return out


def letter_positions(hit):
    """Profile position of every letter of a search hit (None for letters
    that sit between two profile positions)."""
    out, pos = [], hit["hmm_from"]
    for h, t in zip(hit["hmm_text"], hit["target_text"]):
        if h == ".":
            out.append(None)
            continue
        if t != "-":
            out.append(pos)
        pos += 1
    return out


def gene_sites(ref, gene_start, gene_end, hmm):
    """Ref positions of the closing loop's 3' side (first letter of the
    ordinary 5S start) and of the GAA bulge, from the gene's own alignment."""
    lo = max(0, gene_start - 30)
    window = ref[lo:gene_end + 30]
    hits = [h for h in fives.search(hmm, [("w", window)]) if h["strand"] == "+"]
    if not hits:
        return None
    hit = max(hits, key=lambda h: h["bits"])
    pos = letter_positions(hit)
    sites = {"first_position": hit["hmm_from"], "bits": hit["bits"]}
    prev = None
    for i, p in enumerate(pos):
        if p is None:
            continue
        if p > L and "closing" not in sites:
            sites["closing"] = lo + hit["start"] + i
            # letters between the ordinary 3' end and 5' start: the closing loop
            k = i
            while k > 0 and pos[k - 1] is None:
                k -= 1
            sites["closing_loop_letters"] = i - k
        here = (p - 1) % L + 1
        # the GAA site: where the gene passes from before position 50 to it
        if "gaa" not in sites and prev is not None and prev < GAA_POSITION <= here:
            sites["gaa"] = lo + hit["start"] + i
        prev = here
    if "closing" not in sites or "gaa" not in sites:
        return None
    sites["position_of"] = {lo + hit["start"] + i: p for i, p in enumerate(pos) if p is not None}
    return sites


def position_at(position_of, x):
    """Profile position (1..L) of ref position x. Outside the lined-up part it
    is counted on from the nearest lined-up letter and marked with '~'."""
    if x in position_of:
        return str((position_of[x] - 1) % L + 1)
    if not position_of:
        return ""
    nearest = min(position_of, key=lambda k: abs(k - x))
    return "~" + str((position_of[nearest] + (x - nearest) - 1) % L + 1)


def expressed_interval(cover, share=0.1):
    """First and last position whose coverage is at least `share` of the top."""
    if not cover:
        return None
    top = max(cover.values())
    ok = sorted(p for p, n in cover.items() if n >= share * top)
    return ok[0], ok[-1] + 1


SCOPES = [("first_2M_pairs", 0, FIRST_PAIRS), ("whole_run", 0, None),
          ("pairs_2M_to_4M", FIRST_PAIRS, 2 * FIRST_PAIRS),
          ("pairs_10M_to_12M", 5 * FIRST_PAIRS, 6 * FIRST_PAIRS),
          ("pairs_40M_to_42M", 20 * FIRST_PAIRS, 21 * FIRST_PAIRS)]
MARGINS = [MARGIN, 16, 20]   # not below 12: the read alignment sees no shorter overhang


def site_counts(rows, g, b, e, circles, sites, lo_pair, hi_pair, margin):
    """The page's three-site test for the circle ref[b:e] of gene g, on the
    sense reads of the pairs numbered lo_pair..hi_pair (None = to the end)."""
    mine = []
    for r in rows:
        if not r["sense"] or r["pair"] < lo_pair or (hi_pair is not None and r["pair"] >= hi_pair):
            continue
        inside = letters_inside(r["segs"], b, e)
        rival = max((letters_inside(r["segs"], b2, e2) for h, b2, e2 in circles if h != g),
                    default=0)
        if inside >= MIN_IN_GENE and inside > rival:
            mine.append((r, inside))
    own = [(g, b, e)]
    n_junction = sum(1 for r, _ in mine if any(
        junction_kind(d, a, own) == f"self:{g}" and before >= margin and after >= margin
        for d, a, before, after in junction_margins(r)))
    n_any_junction = sum(1 for r, _ in mine if any(
        junction_kind(d, a, own) == f"self:{g}" for d, a, before, after in big_jumps(r)))
    n_gaa = sum(1 for r, _ in mine if sites and crosses(r["segs"], sites["gaa"], margin))
    n_closing = sum(1 for r, _ in mine if sites and crosses(r["segs"], sites["closing"], margin))
    known_start = [r for r, _ in mine if r["segs"][0][0] == 0]
    n_start = sum(1 for r in known_start
                  if sites and abs(r["segs"][0][2] - sites["closing"]) <= 2)
    # reads whose first letter is the first letter of the permuted gene's
    # circle (within 2): RNA that begins at the junction site, not joined there
    n_start_gene = sum(1 for r in known_start if abs(r["segs"][0][2] - b) <= 2)
    n_turn = sum(1 for _, inside in mine if inside > e - b)
    three = [n_junction, n_gaa, n_closing]
    ratio = min(three) / max(three) if max(three) else 0.0
    start_share = n_start / len(known_start) if known_start else 0.0
    return [len(mine), n_junction, n_any_junction, n_gaa, n_closing,
            f"{ratio:.3f}", n_start, len(known_start), f"{start_share:.3f}", n_turn,
            "yes" if mine and ratio >= MIN_RATIO and start_share <= MAX_START_SHARE else "no",
            sites["closing"] if sites else "", sites["gaa"] if sites else "",
            sites["closing_loop_letters"] if sites else "", n_start_gene]


def analyse(run, rna_dir, hmm, permuted_genes):
    with open(Path(rna_dir) / f"{run}.regions.tsv", newline="") as fh:
        regions = {r["region"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for r in regions.values():
        r["gene_list"] = [(g.split(":")[0], int(g.split(":")[1].split("-")[0]),
                           int(g.split(":")[1].split("-")[1])) for g in r["genes"].split(";")]
    with open(Path(rna_dir) / f"{run}.filter.json") as fh:
        info = json.load(fh)
    by_region = defaultdict(list)
    for row in read_rows(Path(rna_dir) / f"{run}.reads.tsv.gz"):
        by_region[row["region"]].append(row)

    out = {"regions": [], "jumps": [], "circles": [], "sites": [], "site_variants": [],
           "controls": [], "other_gene": []}
    for name, reg in regions.items():
        rows = by_region.get(name, [])
        pairs = {r["pair"] for r in rows}
        m2 = [r for r in rows if r["mate"] == "2"]
        out["regions"].append([run, name, reg["kind"], len(rows), len(pairs),
                               sum(1 for r in m2 if r["orientation"] == "+"), len(m2),
                               sum(1 for p in pairs if p < FIRST_PAIRS)])
        counts, pair_sets = Counter(), defaultdict(set)
        for r in rows:
            for d, a, before, after in big_jumps(r):
                counts[(d, a)] += 1
                pair_sets[(d, a)].add(r["pair"])
        permuted = any(g in permuted_genes for g, _, _ in reg["gene_list"])
        circles = []
        if permuted:
            for g, gs, ge in reg["gene_list"]:
                c = find_circle(counts, gs, ge)
                if c:
                    circles.append((g, c["acceptor"], c["donor"]))
                else:
                    out["circles"].append([run, g, "", "", "", "no end-to-start junction found",
                                           0, 0, 0, 0, 0, 0, 0, "", ""])
        for (d, a), n in sorted(counts.items(), key=lambda kv: -kv[1]):
            if n >= 2:
                out["jumps"].append([run, name, d, a, "back" if a < d else "forward",
                                     abs(d - a), n, len(pair_sets[(d, a)]),
                                     junction_kind(d, a, circles) if circles else ""])
        if permuted:
            kinds, kind_pairs = Counter(), defaultdict(set)
            exact = Counter()
            for r in rows:
                for d, a, before, after in big_jumps(r):
                    k = junction_kind(d, a, circles)
                    kinds[k] += 1
                    kind_pairs[k].add(r["pair"])
                    for g, b, e in circles:
                        if (d, a) == (e, b):
                            exact[g] += 1
            for g, b, e in circles:
                sites = gene_sites(reg["ref"], *[x[1:] for x in reg["gene_list"] if x[0] == g][0], hmm)
                pos_of = sites["position_of"] if sites else {}
                other = [h for h, _, _ in circles if h != g]
                out["circles"].append([
                    run, g, b, e, e - b, reg["ref"][b:e], exact[g],
                    kinds[f"self:{g}"], len(kind_pairs[f"self:{g}"]),
                    sum(kinds[f"other:{g}>{h}"] for h in other),
                    kinds[f"removed:{g}"], kinds[f"end_elsewhere:{g}"],
                    kinds[f"elsewhere_to_start:{g}"],
                    # profile positions of the last letter of the circle and of its first
                    position_at(pos_of, e - 1), position_at(pos_of, b)])
                for scope, lo_pair, hi_pair in SCOPES:
                    for margin in MARGINS:
                        row = site_counts(rows, g, b, e, circles, sites, lo_pair, hi_pair, margin)
                        target = "sites" if margin == MARGIN and scope in ("first_2M_pairs", "whole_run") \
                            else "site_variants"
                        out[target].append([run, g, scope, margin] + row)
            out["other_gene"].extend([run] + row for row in other_gene_rows(rows, circles, reg["ref"]))
            unplaced = kinds["unplaced"]
            out["circles"].append([run, f"{name}:unplaced", "", "", "", "", "", unplaced,
                                   len(kind_pairs["unplaced"]), "", "", "", "", "", ""])
        else:
            cover = Counter()
            sense = [r for r in rows if r["sense"]]
            for r in sense:
                for r0, r1, j in r["segs"]:
                    for p in range(j, j + (r1 - r0)):
                        cover[p] += 1
            for g, gs, ge in reg["gene_list"]:
                seen = expressed_interval({p: n for p, n in cover.items()
                                           if gs - 100 <= p < ge + 100})
                for label, (cs, ce) in (("annotated", (gs, ge)), ("from_reads", seen or (gs, ge))):
                    reach = [r for r in sense if any(
                        ce - END_WINDOW <= j + (r1 - r0) and j < ce for r0, r1, j in r["segs"])]
                    joined = [r for r in reach if any(
                        d > a and d >= ce - END_WINDOW and a <= cs + END_WINDOW and d <= ce + END_WINDOW
                        and a >= cs - END_WINDOW for d, a, _, _ in big_jumps(r))]
                    all_pairs = {r["pair"] for r in rows if any(
                        ce - END_WINDOW <= j + (r1 - r0) and j < ce for r0, r1, j in r["segs"])}
                    joined_any = sum(1 for r in rows if any(
                        d > a and near(d, ce) and near(a, cs) for d, a, _, _ in big_jumps(r)))
                    share = len(joined) / len(reach) if reach else 0.0
                    out["controls"].append([
                        run, g, label, cs, ce, ce - cs, len(sense), len(reach), len(joined),
                        f"{share:.4f}", "yes" if reach and share < MAX_JOINED else "no",
                        len(all_pairs), joined_any,
                        sum(n for (d, a), n in counts.items() if d - a > SMALL)])
    out["controls"].extend(pooled_copies(out["controls"]))
    return out, info


def other_gene_rows(rows, circles, ref):
    """Reads that go from the end of one gene's circle to the start of the
    other gene's. The two genes are alike, so the letters after the jump are
    compared with the first gene's own start:
      same        they are the same letters in both genes (cannot be told
                  apart; such a read may be an ordinary end-to-own-start read)
      adapter     they differ only in the last two letters before an adapter
                  tail (the adapter's first letters, laid on the reference)
      other gene  they have letters of the other gene.
    A transcript of both genes spliced from the first to the second would
    follow the second gene to the read's end; `longest` and `back` show
    whether any read does."""
    span = dict((g, (b, e)) for g, b, e in circles)
    found = defaultdict(lambda: {"reads": 0, "pairs": set(), "same": 0, "adapter": 0,
                                 "other": 0, "stretch": [0], "back": 0, "ends": 0,
                                 "elsewhere": 0})
    for r in rows:
        segs = r["segs"]
        for i, j in enumerate(r["jumps_"]):
            if j is None or abs(j[0] - j[1]) <= SMALL:
                continue
            kind = junction_kind(j[0], j[1], circles)
            if not kind.startswith("other:"):
                continue
            g, h = kind[6:].split(">")
            f = found[(g, h)]
            f["reads"] += 1
            f["pairs"].add(r["pair"])
            r0, r1, at = segs[i + 1]
            n = r1 - r0
            own_at = span[g][0] + (at - span[h][0])
            differ = [k for k in range(n) if ref[at + k] != ref[own_at + k]]
            last = i + 2 >= len(segs)
            if not differ:
                f["same"] += 1
            elif last and r.get("tail_adapter") == "1" and min(differ) >= n - 2:
                f["adapter"] += 1
            else:
                f["other"] += 1
                f["stretch"].append(n)
                if last:
                    f["ends"] += 1
                elif span[g][0] <= segs[i + 2][2] < span[g][1]:
                    f["back"] += 1
                else:
                    f["elsewhere"] += 1
    return [[g, h, f["reads"], len(f["pairs"]), f["same"], f["adapter"], f["other"],
             max(f["stretch"]), f["back"], f["ends"], f["elsewhere"]]
            for (g, h), f in sorted(found.items())]


def pooled_copies(rows):
    """One extra row per genome with several ordinary 5S genes (names like
    X_5S_1, X_5S_2): their counts added up."""
    groups = defaultdict(list)
    for row in rows:
        m = re.fullmatch(r"(.+_5S)_\d+", row[1])
        if m:
            groups[(row[0], m.group(1), row[2])].append(row)
    out = []
    for (run, name, label), members in sorted(groups.items()):
        if len(members) < 2:
            continue
        sense, reach, joined, pairs, any_mate, back = (
            sum(int(r[i]) for r in members) for i in (6, 7, 8, 11, 12, 13))
        share = joined / reach if reach else 0.0
        out.append([run, f"{name} (all copies)", label, "", "", "", sense, reach, joined,
                    f"{share:.4f}", "yes" if reach and share < MAX_JOINED else "no",
                    pairs, any_mate, back])
    return out


def filter_problems(info):
    """What is wrong with a run's filter.json, as a list of words (empty if
    the run was read completely and matched the archive's checksums)."""
    out = []
    if not info.get("complete_run"):
        out.append("not a complete run")
    if not info.get("md5_matches_archive") or not all(info["md5_matches_archive"]):
        out.append("checksum mismatch")
    if info.get("pairs_read") != info.get("pairs_expected"):
        out.append("read count differs from the archive's")
    return out


SITE_COLS = ["run", "gene", "scope", "margin", "sense_reads", "cross_junction",
             "cross_junction_12_or_more", "cross_gaa", "cross_closing_loop",
             "lowest_over_highest", "start_at_ordinary_5prime", "reads_with_known_start",
             "start_share", "longer_than_one_turn", "circle_called", "closing_site", "gaa_site",
             "closing_loop_letters", "start_at_junction_site"]
HEADERS = {
    "regions": ["run", "region", "kind", "reads", "pairs", "read2_sense", "read2_all",
                "pairs_in_first_2M"],
    "jumps": ["run", "region", "donor", "acceptor", "direction", "letters", "reads", "pairs", "kind"],
    "circles": ["run", "gene", "acceptor", "donor", "circle_length", "circle_sequence",
                "reads_exact_junction", "reads_end_to_own_start", "pairs_end_to_own_start",
                "reads_end_to_other_gene_start", "reads_circle_removed",
                "reads_end_to_elsewhere", "reads_elsewhere_to_start",
                "profile_position_last_letter", "profile_position_first_letter"],
    "sites": SITE_COLS,
    "site_variants": SITE_COLS,
    "other_gene": ["run", "from_gene", "to_gene", "reads", "pairs",
                   "same_letters_as_own_start", "differ_only_by_adapter_letters",
                   "with_letters_of_other_gene", "longest_stretch_on_other_gene",
                   "of_them_then_back_on_first_gene", "of_them_read_ends_there",
                   "of_them_then_elsewhere"],
    "run_counts": ["run", "pairs_in_archive", "pairs_read", "pairs_kept", "md5_of_both_files_matches",
             "reconnects", "returns_after_damaged_data"],
    "controls": ["run", "rna", "ends", "start", "end", "length", "sense_reads",
                 "sense_reads_reaching_3prime_end", "of_them_joined_to_own_start", "share_joined",
                 "under_2_percent", "pairs_reaching_3prime_end", "reads_joined_any_mate",
                 "back_jumps_in_region"],
}


def main():
    rna_dir, targets, hmm_path, out_dir = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
    out_dir.mkdir(parents=True, exist_ok=True)
    hmm = fives.load_hmm(hmm_path)
    with open(targets, newline="") as fh:
        permuted_genes = {r["name"] for r in csv.DictReader(fh, delimiter="\t")
                          if r["source"] == "permuted"}
    runs = sorted(Path(p).name.split(".")[0] for p in glob.glob(str(Path(rna_dir) / "*.reads.tsv.gz")))
    tables = {k: [] for k in HEADERS if k != "run_counts"}
    run_rows = []
    for run in runs:
        with open(Path(rna_dir) / f"{run}.filter.json") as fh:
            problems = filter_problems(json.load(fh))
        if problems:
            raise SystemExit(f"{run}: the read filter did not finish cleanly ({', '.join(problems)})")
        got, info = analyse(run, rna_dir, hmm, permuted_genes)
        for k in tables:
            tables[k].extend(got[k])
        run_rows.append([run, info["pairs_expected"], info["pairs_read"], info["pairs_kept"],
                         "yes" if all(info["md5_matches_archive"]) else "no",
                         sum(info.get("reconnects", [])),
                         info.get("returns_after_damaged_data", 0)])
        print(f"{run}: {info['pairs_read']} pairs read, {info['pairs_kept']} kept")
    tables["run_counts"] = run_rows
    for k, rows in tables.items():
        with open(out_dir / f"rna_{k}.tsv", "w", newline="\n") as fh:
            fh.write("\t".join(HEADERS[k]) + "\n")
            for row in rows:
                fh.write("\t".join(str(v) for v in row) + "\n")


if __name__ == "__main__":
    main()
