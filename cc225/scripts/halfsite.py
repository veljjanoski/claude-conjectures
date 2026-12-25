"""The half-site test: does the reverse strand upstream of a small serine
recombinase (SSR) gene carry a look-alike of the repeat?

Page rule: "The reverse strand was searched 60-200 nucleotides upstream of
each resolvase gene for any of these repeat sequences", at most three
mismatches (four in the page's third clade); own variant against the other
clade's variant.

Here, for every gene with 400 letters of upstream sequence kept by the scan:
  window    the 140 letters from 200 to 61 before the gene's first letter
            (alternatives: 0-60, 200-400, 0-400)
  match     one of the class's 16-letter sequences with at most K mismatches,
            lying wholly inside the window, read on the strand opposite to the
            gene (control: the gene's own strand); the two letters after it
            are reported, not required. Per gene and class only the best
            match is kept (fewest mismatches, then nearest the gene). A
            match that is itself a called repeat (collect.py) is flagged
  groups    the array-associated SSR groups of clades.py by label, all other
            intact SSR genes by family, large serine recombinase genes, and
            random genes of the same genomes (random-place control)

Writes RESULTS/<tag>_halfsite_loci.tsv and _halfsite_summary.tsv.

Usage:
    python -I halfsite.py DATA_DIR RESULTS_DIR TAG
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import repeats as R

WINDOWS = {"60-200": (60, 200), "0-60": (0, 60), "200-400": (200, 400), "0-400": (0, 400)}
MAX_MM = 4
CLASSES = {"marine": R.MARINE, "chryseo": R.CHRYSEO}


def read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def best_hit(away, lo, hi, patterns, max_mm=MAX_MM):
    """Best match of any pattern lying wholly within away[lo:hi].

    `away` is a sequence read away from the gene: away[0] is the letter next
    to the gene's first letter. Returns (mismatches, distance of the match's
    first letter from the gene, the two letters after the match) or None;
    ties go to the match nearest the gene, then to the earlier pattern.
    """
    best = None
    for p in patterns:
        for i, mm in R.hamming_hits(away[lo:hi], p, max_mm):
            cand = (mm, lo + i, away[lo + i + 16: lo + i + 18])
            if best is None or cand[:2] < best[:2]:
                best = cand
    return best


def scan_upstream(up):
    """All best hits for one gene. `up` is the 400 letters before the gene on
    its coding strand. Returns {(window, strand, class): (mm, distance, tail)}."""
    reverse = R.revcomp(up)          # opposite strand, read away from the gene
    forward = up[::-1]               # gene's strand, read away from the gene: patterns must be reversed too
    out = {}
    for wname, (lo, hi) in WINDOWS.items():
        for cname, pats in CLASSES.items():
            out[(wname, "reverse", cname)] = best_hit(reverse, lo, hi, pats)
            # forward-strand control: the repeat read towards the gene on the coding strand.
            # In `forward` (reversed text) that is the reversed pattern; report distance alike.
            h = best_hit(forward, lo, hi, [p[::-1] for p in pats])
            out[(wname, "forward", cname)] = None if h is None else (h[0], h[1], "")
    return out


def main():
    data_dir, results, tag = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    genomes = {g["accession"]: g for g in read(results / f"{tag}_genomes.tsv")}
    ssr = {(r["accession"], r["gene"]): r for r in read(results / f"{tag}_ssr.tsv")}
    grp = {(r["accession"], r["gene"]): r for r in read(results / f"{tag}_ssr_groups.tsv")}
    coords = {k: (r["contig"], int(r["start"]), int(r["end"]), r["strand"]) for k, r in ssr.items()}
    for r in read(results / f"{tag}_control_genes.tsv"):
        coords[(r["accession"], r["gene"])] = (r["contig"], int(r["start"]), int(r["end"]), r["strand"])
    called = {(r["accession"], r["contig"], int(r["start"]), r["strand"]): r["array"]
              for r in read(results / f"{tag}_sites.tsv")}

    def is_repeat(key, hit):
        """'' or 'repeat' or 'array': is this reverse-strand match a called repeat?"""
        if hit is None:
            return ""
        contig, gs, ge, strand = coords[key]
        if strand == "+":
            found = called.get((key[0], contig, gs - hit[1] - R.FOOT, "-"))
        else:
            found = called.get((key[0], contig, ge + hit[1], "+"))
        return "" if found is None else ("repeat" if found == "0" else "array")
    loci = []
    with open(data_dir / f"{tag}_upstream_windows.tsv", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            up = row["upstream_400"]
            if len(up) < 400:
                continue                               # contig ends within 400 letters of the gene
            key = (row["accession"], row["gene"])
            fam = genomes[row["accession"]]["family"]
            fam = fam if fam in ("Flavobacteriaceae", "Weeksellaceae") else "other families"
            if row["kind"] == "control":
                group, g62 = f"random genes, {fam}", ""
            elif row["kind"] == "large":
                group, g62 = f"large serine recombinase genes, {fam}", ""
            else:
                s = ssr[key]
                if s["intact"] != "1":
                    continue
                g = grp[key]
                g62 = g["group62"]
                if g["array_associated"] == "1":
                    group = f"array-associated SSR groups, {g['label']}"
                else:
                    group = f"other intact SSR genes, {fam}"
            hits = scan_upstream(up)
            flags = {c: is_repeat(key, hits[("60-200", "reverse", c)]) for c in CLASSES}
            loci.append((key, group, g62, genomes[row["accession"]]["set"], hits, flags))

    rows = []
    for key, group, g62, set_name, hits, flags in loci:
        row = [key[0], key[1], group, g62, set_name]
        for c in ("marine", "chryseo"):
            h = hits[("60-200", "reverse", c)]
            row += (list(h) if h else ["", "", ""]) + [flags[c]]
        for c in ("marine", "chryseo"):
            h = hits[("60-200", "forward", c)]
            row.append(h[0] if h else "")
        for c in ("marine", "chryseo"):
            h = hits[("0-400", "reverse", c)]
            row += [h[0], h[1]] if h else ["", ""]
        rows.append(row)
    with open(results / f"{tag}_halfsite_loci.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\tgene\tgroup\tgroup62\tset\t"
                 "marine_mismatches\tmarine_distance\tmarine_next2\tmarine_is_called_repeat\t"
                 "chryseo_mismatches\tchryseo_distance\tchryseo_next2\tchryseo_is_called_repeat\t"
                 "forward_marine_mismatches\tforward_chryseo_mismatches\t"
                 "anywhere_marine_mismatches\tanywhere_marine_distance\tanywhere_chryseo_mismatches\tanywhere_chryseo_distance\n")
        for r in sorted(rows):
            fh.write("\t".join(map(str, r)) + "\n")

    def pct(n, d):
        return f"{100 * n / d:.1f}" if d else "NA"

    summary = []
    subsets = [("all genomes", lambda s: True), ("GTDB representatives", lambda s: s == "gtdb-rep")]
    groups = sorted({l[1] for l in loci})
    for sname, keep in subsets:
        for group in groups:
            sel = [l for l in loci if l[1] == group and keep(l[3])]
            n = len(sel)
            if not n:
                continue
            for wname in WINDOWS:
                for strand in ("reverse", "forward"):
                    if strand == "forward" and wname != "60-200":
                        continue
                    for k in (2, 3, 4):
                        if k != 3 and wname != "60-200":
                            continue
                        nm = sum(1 for l in sel if (h := l[4][(wname, strand, "marine")]) and h[0] <= k)
                        nc = sum(1 for l in sel if (h := l[4][(wname, strand, "chryseo")]) and h[0] <= k)
                        nat_m = sum(1 for l in sel if (h := l[4][(wname, strand, "marine")]) and h[0] <= k and h[2] == "AT")
                        nat_c = sum(1 for l in sel if (h := l[4][(wname, strand, "chryseo")]) and h[0] <= k and h[2] == "AT")
                        main_reading = wname == "60-200" and strand == "reverse"
                        rep_m = sum(1 for l in sel if (h := l[4][(wname, strand, "marine")]) and h[0] <= k and l[5]["marine"])
                        rep_c = sum(1 for l in sel if (h := l[4][(wname, strand, "chryseo")]) and h[0] <= k and l[5]["chryseo"])
                        summary.append([sname, group, n, wname, strand, k, nm, pct(nm, n), nc, pct(nc, n),
                                        nat_m if strand == "reverse" else "", nat_c if strand == "reverse" else "",
                                        rep_m if main_reading else "", rep_c if main_reading else ""])
    with open(results / f"{tag}_halfsite_summary.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("genomes\tgroup\tloci\twindow\tstrand\tmax_mismatches\tmarine_match\tpct_marine\tchryseo_match\tpct_chryseo\t"
                 "best_marine_match_followed_by_AT\tbest_chryseo_match_followed_by_AT\t"
                 "marine_match_is_a_called_repeat\tchryseo_match_is_a_called_repeat\n")
        for r in summary:
            fh.write("\t".join(map(str, r)) + "\n")

    # the two letters after the match, and where the match lies, for the main reading
    extra = []
    for group in groups:
        for c in ("marine", "chryseo"):
            hs = [l[4][("60-200", "reverse", c)] for l in loci if l[1] == group]
            hs = [h for h in hs if h and h[0] <= 3]
            if len(hs) < 5:
                continue
            tails = Counter(h[2] for h in hs)
            dist = sorted(h[1] for h in hs)
            extra.append([group, c, len(hs), ";".join(f"{t}:{n}" for t, n in tails.most_common(5)),
                          dist[len(dist) // 2], dist[0], dist[-1],
                          ";".join(f"{d}:{n}" for d, n in Counter(dist).most_common(3))])
    with open(results / f"{tag}_halfsite_detail.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("group\tclass\tmatches\tnext_two_letters\tmedian_distance\tmin_distance\tmax_distance\tcommonest_distances\n")
        for r in extra:
            fh.write("\t".join(map(str, r)) + "\n")
    for r in summary:
        if r[0] == "all genomes" and r[3] == "60-200" and r[4] == "reverse" and r[5] == 3:
            print(r[1].ljust(48), "loci", r[2], "marine", r[6], r[7] + "%", "chryseo", r[8], r[9] + "%")


if __name__ == "__main__":
    main()
