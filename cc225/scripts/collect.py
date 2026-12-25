"""Turn the per-genome scan files into flat tables.

Rules fixed here (the page leaves them open; alternatives are counted in
*_census_variants.tsv and by later scripts):

  repeat      one of the five 16-letter sequences, at most 2 mismatches,
              followed by AT; overlapping matches resolved by repeats.call_sites
  array       same-strand repeats, start to start at most 4,000 letters apart,
              three or more (repeats.call_arrays)
  small serine recombinase gene ("SSR gene")
              a predicted protein with a Pfam Resolvase (PF00239) domain at or
              above Pfam's own cut-off (23.3 bits) and no Recombinase (PF07508)
              or Zn_ribbon_recom (PF13408) domain, which mark the LARGE serine
              recombinases
  intact      SSR gene whose Resolvase match covers profile positions 15 to
              130 (of 146), whose protein is 150 to 300 amino acids long, and
              which is not cut off by a contig end
  windows     a repeat is "downstream" of a gene when its 18 letters lie wholly
              within the 8,000 letters after the gene's last letter, "upstream"
              when wholly within the 8,000 before its first; "same" when the
              repeat reads on the gene's coding strand
  complete flanks   at least 8,000 letters of contig on both sides of the gene
  array's upstream  the 10,000 letters before the first repeat of the array,
              in the reading direction of the repeats; "assessed" arrays have
              all 10,000 on the contig. The mirror image (the 10,000 letters
              after the last repeat) is recorded too, as a control

Writes RESULTS/<tag>_genomes.tsv, _sites.tsv, _arrays.tsv, _ssr.tsv, _ssr.faa,
_control_genes.tsv (the same window counts around 20 random genes per genome),
_census_variants.tsv, and in DATA_DIR (too large for the repository)
<tag>_upstream_windows.tsv (400 letters upstream of SSR and control genes, for
halfsite.py) and <tag>_site_flanks.tsv.gz (for cassette_pairs.py).

Usage:
    python -I collect.py LIST.tsv DATA_DIR RESULTS_DIR TAG [workers=6]
"""
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import repeats as R

GA_RESOLVASE = 23.3
GA_LARGE = {"PF07508": 21.1, "PF13408": 25.3}
GA_HTH7 = 23.8
WINDOW = 8000
ARRAY_UPSTREAM = 10000
INTACT_LEN = (150, 300)
INTACT_HMM = (15, 130)
MAX_WORKERS = 6

# alternative readings of the mapping and array rules: (label, call_sites options, call_arrays options)
VARIANT_RULES = [
    ("page rule: <=2 mismatches, AT, 4 kb start to start, >=3", dict(max_mm=2, need_at=True), dict()),
    ("<=1 mismatch", dict(max_mm=1, need_at=True), dict()),
    ("exact match only", dict(max_mm=0, need_at=True), dict()),
    ("<=3 mismatches", dict(max_mm=3, need_at=True), dict()),
    ("<=2 mismatches, AT not required", dict(max_mm=2, need_at=False), dict()),
    ("4 kb measured between repeats, not start to start", dict(max_mm=2, need_at=True), dict(measure="gap")),
    ("2 kb apart", dict(max_mm=2, need_at=True), dict(max_dist=2000)),
    ("8 kb apart", dict(max_mm=2, need_at=True), dict(max_dist=8000)),
    ("two or more repeats", dict(max_mm=2, need_at=True), dict(min_n=2)),
    ("four or more repeats", dict(max_mm=2, need_at=True), dict(min_n=4)),
    ("arrays of one variant class only", dict(max_mm=2, need_at=True), dict(same_class=True)),
    ("marine sequences only", dict(max_mm=2, need_at=True, classes=("marine",)), dict()),
    ("Chryseobacterium sequences only", dict(max_mm=2, need_at=True, classes=("chryseo",)), dict()),
]


NCBI_SYNONYM = {"Muricauda": "Flagellimonas", "Allomuricauda": "Flagellimonas"}   # older names of the same genus


def _ncbi_words(taxonomy):
    """Organism name of an NCBI-only genome as words, without brackets,
    "uncultured" or "Candidatus", the genus mapped to the name GTDB uses."""
    w = taxonomy.replace("NCBI: ", "").replace("[", "").replace("]", "").split()
    while w and w[0] in ("uncultured", "Candidatus"):
        w = w[1:]
    if w:
        w[0] = NCBI_SYNONYM.get(w[0], w[0])
    return w


def genus_of(taxonomy):
    """GTDB genus (with GTDB's suffix, e.g. Maribacter_A), or the NCBI genus."""
    if ";g__" in taxonomy:
        return taxonomy.split(";g__")[1].split(";")[0]
    w = _ncbi_words(taxonomy)
    return w[0] if w else "unknown"


def species_of(set_name, taxonomy):
    """A label that is the same for a GTDB genome and an NCBI-only genome of
    the same named species: genus without GTDB's suffix, plus the species
    word. NCBI-only genomes without a species name ("sp.", "uncultured") all
    get "<genus> unnamed": they count as ONE species where a rule asks for a
    number of species, and they are left out of the species-split control."""
    if ";s__" in taxonomy:
        genus, _, word = taxonomy.split(";s__")[1].partition(" ")
        return genus.split("_")[0] + " " + word
    w = _ncbi_words(taxonomy)
    named = len(w) >= 2 and w[1] != "sp." and "uncultured" not in taxonomy
    return f"{w[0]} {w[1]}" if named else f"{w[0] if w else 'unknown'} unnamed"


def group_of(taxonomy):
    """Coarse lineage: GTDB family, or for NCBI-only genomes the family of the queried genus."""
    if ";f__" in taxonomy:
        return taxonomy.split(";f__")[1].split(";")[0]
    return "Weeksellaceae" if genus_of(taxonomy) == "Chryseobacterium" else "Flavobacteriaceae"


def ssr_genes(record):
    """Per gene index: SSR description, for genes passing the SSR rule."""
    by_gene = defaultdict(list)
    for h in record["hits"]:
        by_gene[h[0]].append(h)
    out = {}
    for gi, hs in by_gene.items():
        res = [h for h in hs if h[1] == "PF00239" and h[3] >= GA_RESOLVASE]
        if not res:
            continue
        large = sorted({h[1] for h in hs if h[1] in GA_LARGE and h[3] >= GA_LARGE[h[1]]})
        best = max(res, key=lambda h: h[3])
        ci, s, e, strand, pb, pe, start_type = record["genes"][gi]
        length = len(record["resolvase_genes"][str(gi)]["protein"])
        partial = bool(pb or pe)
        intact = (not large and not partial and INTACT_LEN[0] <= length <= INTACT_LEN[1]
                  and best[4] <= INTACT_HMM[0] and best[5] >= INTACT_HMM[1])
        out[gi] = dict(contig=ci, start=s, end=e, strand=strand, length=length, score=best[3],
                       hmm_from=best[4], hmm_to=best[5], large=",".join(large),
                       hth7=any(h[1] == "PF02796" and h[3] >= GA_HTH7 for h in hs),
                       partial=partial, start_type=start_type, intact=intact,
                       kind="large" if large else "small")
    return out


def quadrant(gene_start, gene_end, gene_strand, pos, site_strand, window=WINDOW):
    """Where the repeat footprint [pos, pos+18) lies relative to the gene:
    'dn_same', 'dn_anti', 'up_same', 'up_anti', or None (outside both windows
    or touching the gene)."""
    end = pos + R.FOOT
    if gene_strand == "+":
        if pos >= gene_end and end <= gene_end + window:
            side = "dn"
        elif end <= gene_start and pos >= gene_start - window:
            side = "up"
        else:
            return None
    else:
        if end <= gene_start and pos >= gene_start - window:
            side = "dn"
        elif pos >= gene_end and end <= gene_end + window:
            side = "up"
        else:
            return None
    return side + ("_same" if site_strand == gene_strand else "_anti")


def process(args):
    acc, set_name, taxonomy, note, data_dir = args
    path = Path(data_dir) / "scan" / f"{acc}.json.gz"
    if not path.exists():
        return None
    with gzip.open(path, "rt", encoding="ascii") as fh:
        rec = json.load(fh)
    contigs = rec["contigs"]
    raw_by_contig = defaultdict(list)
    flank_of = {}
    for ci, start, strand, vi, mm, tail, up, foot, down in rec["sites"]:
        raw_by_contig[ci].append((start, strand, vi, mm, tail))
        flank_of[(ci, start, strand)] = (up, foot, down)

    # census under every rule
    variants = []
    main_sites, main_arrays, dropped_main = {}, [], 0
    for label, site_opt, array_opt in VARIANT_RULES:
        n_sites = n_arrays = n_in_arrays = 0
        n_class = Counter()
        for ci, raw in raw_by_contig.items():
            kept, dropped = R.call_sites(raw, **site_opt)
            arrays = R.call_arrays(kept, **array_opt)
            n_sites += len(kept)
            n_arrays += len(arrays)
            n_in_arrays += sum(len(a) for a in arrays)
            for s in kept:
                n_class[R.CLASS_OF[s[2]]] += 1
            if label == VARIANT_RULES[0][0]:
                main_sites[ci] = kept
                dropped_main += dropped
                main_arrays += [(ci, a) for a in arrays]
        variants.append((label, n_sites, n_class["marine"], n_class["chryseo"], n_arrays, n_in_arrays))

    # genes per contig, for the intergenic flag
    genes_by_contig = defaultdict(list)
    for gi, g in enumerate(rec["genes"]):
        genes_by_contig[g[0]].append((g[1], g[2], gi))
    ssr = ssr_genes(rec)

    array_of = {}
    array_rows = []
    for ai, (ci, arr) in enumerate(main_arrays, 1):
        strand = arr[0][1]
        clen = contigs[ci][1]
        first, last = arr[0][0], arr[-1][0]
        for s in arr:
            array_of[(ci, s[0], s[1])] = ai
        room = first if strand == "+" else clen - (first + R.FOOT)       # letters before the first repeat
        # SSR genes wholly inside the 10 kb before the first repeat
        near = []
        for gi, g in ssr.items():
            if g["contig"] != ci:
                continue
            if strand == "+":
                dist = first - g["end"]
            else:
                dist = g["start"] - (first + R.FOOT)
            span = g["end"] - g["start"]
            if 0 <= dist and dist + span <= ARRAY_UPSTREAM:
                near.append((dist, gi, g["strand"] == strand, g["intact"], g["kind"]))
        near.sort()
        # mirror image, for a control: SSR genes wholly inside the 10 kb AFTER the last repeat
        room_after = clen - (last + R.FOOT) if strand == "+" else last
        after = []
        for gi, g in ssr.items():
            if g["contig"] != ci:
                continue
            if strand == "+":
                dist = g["start"] - (last + R.FOOT)
            else:
                dist = last - g["end"]
            span = g["end"] - g["start"]
            if 0 <= dist and dist + span <= ARRAY_UPSTREAM:
                after.append((dist, gi, g["strand"] == strand, g["intact"], g["kind"]))
        after.sort()
        lo, hi = min(first, last) + R.FOOT, max(first, last)
        inside = sum(1 for g in ssr.values() if g["contig"] == ci and g["intact"] and g["start"] >= lo and g["end"] <= hi)
        classes = Counter(R.CLASS_OF[s[2]] for s in arr)

        def listing(items):
            return ";".join(f"{gi}:{d}:{'same' if same else 'anti'}:{'intact' if intact else 'notintact'}:{kind}"
                            for d, gi, same, intact, kind in items)

        array_rows.append([acc, ai, contigs[ci][0], strand, min(first, last), max(first, last) + R.FOOT, len(arr),
                           classes["marine"], classes["chryseo"], room, int(room >= ARRAY_UPSTREAM), listing(near),
                           room_after, int(room_after >= ARRAY_UPSTREAM), listing(after), inside])

    site_rows, flank_rows = [], []
    for ci, kept in main_sites.items():
        clen = contigs[ci][1]
        gl = genes_by_contig.get(ci, [])
        for start, strand, vi, mm, tail in kept:
            inter = not any(gs < start + R.FOOT and ge > start for gs, ge, _ in gl)
            aid = array_of.get((ci, start, strand), 0)
            site_rows.append([acc, contigs[ci][0], start, strand, vi, R.CLASS_OF[vi], mm, aid, int(inter),
                              min(start, clen - start - R.FOOT)])
            up, foot, down = flank_of[(ci, start, strand)]
            flank_rows.append([acc, contigs[ci][0], start, strand, R.CLASS_OF[vi], aid, up, foot, down])
    # look-alike places for controls: 3 mismatches, or not followed by AT, and not overlapping a called repeat
    called = {ci: [s[0] for s in kept] for ci, kept in main_sites.items()}
    for ci, raw in raw_by_contig.items():
        for start, strand, vi, mm, tail in raw:
            if (mm == 3 or tail != "AT") and not any(abs(start - c) < R.FOOT for c in called.get(ci, [])):
                up, foot, down = flank_of[(ci, start, strand)]
                kind = "lookalike3" if mm == 3 else "lookalike_noAT"
                flank_rows.append([acc, contigs[ci][0], start, strand, kind + ":" + R.CLASS_OF[vi], 0, up, foot, down])

    ssr_rows, faa, half_rows = [], [], []
    for gi in sorted(ssr):
        g = ssr[gi]
        ci = g["contig"]
        clen = contigs[ci][1]
        q = Counter()
        inside = 0
        for s in main_sites.get(ci, []):
            k = quadrant(g["start"], g["end"], g["strand"], s[0], s[1])
            if k:
                q[k + ":" + R.CLASS_OF[s[2]]] += 1
            elif s[0] < g["end"] and s[0] + R.FOOT > g["start"]:
                inside += 1
        room_up = g["start"] if g["strand"] == "+" else clen - g["end"]
        room_dn = clen - g["end"] if g["strand"] == "+" else g["start"]
        gid = f"{acc}|{gi}"
        ssr_rows.append([acc, gi, contigs[ci][0], g["start"], g["end"], g["strand"], g["length"], g["score"],
                         g["hmm_from"], g["hmm_to"], g["kind"], g["large"], int(g["hth7"]), int(g["partial"]),
                         g["start_type"], int(g["intact"]), room_up, room_dn,
                         int(room_up >= WINDOW and room_dn >= WINDOW)]
                        + [q[k + ":" + c] for k in ("dn_same", "dn_anti", "up_same", "up_anti")
                           for c in ("marine", "chryseo")] + [inside])
        info = rec["resolvase_genes"][str(gi)]
        if g["kind"] == "small":
            faa.append((gid, info["protein"]))
        half_rows.append([acc, gi, "ssr" if g["kind"] == "small" else "large", info["up"]])
    control_rows = []
    for gi, up in rec["control_upstream"].items():
        g = rec["genes"][int(gi)]
        if g[4] or g[5]:
            continue
        half_rows.append([acc, gi, "control", up])
        ci, gs, ge, gstrand = g[:4]
        clen = contigs[ci][1]
        q = Counter()
        for s in main_sites.get(ci, []):
            k = quadrant(gs, ge, gstrand, s[0], s[1])
            if k:
                q[k] += 1
        room_up = gs if gstrand == "+" else clen - ge
        room_dn = clen - ge if gstrand == "+" else gs
        control_rows.append([acc, gi, contigs[ci][0], gs, ge, gstrand, int(room_up >= WINDOW and room_dn >= WINDOW),
                             q["dn_same"], q["dn_anti"], q["up_same"], q["up_anti"]])

    n_class = Counter(r[5] for r in site_rows)
    genome_row = [acc, set_name, int(note.startswith("atypical")), group_of(taxonomy), genus_of(taxonomy),
                  species_of(set_name, taxonomy),
                  rec["total_length"], len(contigs), len(rec["genes"]), rec["gene_mode"],
                  len(site_rows), n_class["marine"], n_class["chryseo"], dropped_main, len(array_rows),
                  sum(r[6] for r in array_rows),
                  sum(1 for g in ssr.values() if g["kind"] == "small"),
                  sum(1 for g in ssr.values() if g["intact"]),
                  sum(1 for g in ssr.values() if g["kind"] == "large")]
    return genome_row, site_rows, array_rows, ssr_rows, faa, half_rows, flank_rows, variants, control_rows


def write(path, header, rows):
    with open(path, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def main():
    listing, data_dir, results, tag = sys.argv[1:5]
    workers = MAX_WORKERS
    for a in sys.argv[5:]:
        if a.startswith("workers="):
            workers = min(MAX_WORKERS, int(a.split("=")[1]))
    results = Path(results)
    results.mkdir(parents=True, exist_ok=True)
    with open(listing, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    jobs = [(r["accession"], r["set"], r.get("taxonomy") or r.get("gtdb_taxonomy"), r.get("note") or "", data_dir)
            for r in sorted(rows, key=lambda r: r["accession"])]
    genomes, sites, arrays, ssr, faa, half, missing, control = [], [], [], [], [], [], [], []
    totals = {label: [0, 0, 0, 0, 0, 0] for label, _, _ in VARIANT_RULES}     # sites, marine, chryseo, arrays, in arrays, genomes
    flank_path = Path(data_dir) / f"{tag}_site_flanks.tsv.gz"
    with Pool(workers) as pool, gzip.open(flank_path, "wt", encoding="ascii", newline="\n", compresslevel=5) as ff:
        ff.write("accession\tcontig\tstart\tstrand\tkind\tarray\tup\tfoot\tdown\n")
        for job, res in zip(jobs, pool.imap(process, jobs, chunksize=8)):
            if res is None:
                missing.append(job[0])
                continue
            g, s, a, r, f, h, fl, v, c = res
            control += c
            genomes.append(g)
            sites += s
            arrays += a
            ssr += r
            faa += f
            half += h
            for row in fl:
                ff.write("\t".join(map(str, row)) + "\n")
            for label, n_sites, n_mar, n_chr, n_arr, n_in in v:
                t = totals[label]
                t[0] += n_sites; t[1] += n_mar; t[2] += n_chr; t[3] += n_arr; t[4] += n_in; t[5] += n_arr > 0
    write(results / f"{tag}_genomes.tsv",
          ["accession", "set", "ncbi_atypical", "family", "genus", "species", "total_length", "contigs", "genes", "gene_mode",
           "repeats", "repeats_marine", "repeats_chryseo", "dropped_overlaps", "arrays", "repeats_in_arrays",
           "ssr_genes", "ssr_intact", "large_serine_recombinase_genes"], genomes)
    write(results / f"{tag}_sites.tsv",
          ["accession", "contig", "start", "strand", "variant", "class", "mismatches", "array", "intergenic",
           "distance_to_contig_end"], sites)
    write(results / f"{tag}_arrays.tsv",
          ["accession", "array", "contig", "strand", "start", "end", "repeats", "marine", "chryseo",
           "letters_before_first_repeat", "assessed_10kb", "ssr_genes_within_10kb_upstream",
           "letters_after_last_repeat", "assessed_10kb_after", "ssr_genes_within_10kb_after_last_repeat",
           "intact_ssr_genes_between_first_and_last_repeat"], arrays)
    write(results / f"{tag}_ssr.tsv",
          ["accession", "gene", "contig", "start", "end", "strand", "protein_length", "resolvase_score",
           "hmm_from", "hmm_to", "kind", "large_domains", "hth7", "partial", "start_codon", "intact",
           "letters_upstream", "letters_downstream", "complete_flanks",
           "dn_same_marine", "dn_same_chryseo", "dn_anti_marine", "dn_anti_chryseo",
           "up_same_marine", "up_same_chryseo", "up_anti_marine", "up_anti_chryseo", "repeats_touching_gene"], ssr)
    write(results / f"{tag}_control_genes.tsv",
          ["accession", "gene", "contig", "start", "end", "strand", "complete_flanks",
           "dn_same", "dn_anti", "up_same", "up_anti"], control)
    with open(results / f"{tag}_ssr.faa", "w", newline="\n") as fh:
        for gid, p in faa:
            fh.write(f">{gid}\n{p}\n")
    write(Path(data_dir) / f"{tag}_upstream_windows.tsv", ["accession", "gene", "kind", "upstream_400"], half)
    write(results / f"{tag}_census_variants.tsv",
          ["rule", "genomes", "repeats", "repeats_marine", "repeats_chryseo", "arrays", "repeats_in_arrays",
           "genomes_with_arrays"],
          [[label, len(genomes)] + totals[label] for label, _, _ in VARIANT_RULES])
    print(f"{len(genomes)} genomes collected, {len(missing)} without a scan file")
    for label, _, _ in VARIANT_RULES[:1]:
        t = totals[label]
        print(f"{label}: {t[0]} repeats, {t[3]} arrays in {t[5]} genomes")


if __name__ == "__main__":
    main()
