"""Independent second count for Claude Conjecture #228, written from recount_spec.md only.

Usage:
    python -I scripts/recount_independent.py selftest
    python -I scripts/recount_independent.py run LIST.tsv DATA_DIR GENES.tsv STRAINS.tsv \
        OUT_REPEATS.tsv [--workers N] > OUT_COUNTS.txt

Readings chosen where the specification is open (marked "CHOICE" in the code):
  * the 7-letter extension of the coding region is clipped at the sequence ends;
  * other classes: all pooled into one count per genome group;
  * part 3: genes are filtered (complete, same strand, contains run+7) first, then the
    one sharing most letters with the run is taken, ties going to the first in the file;
    translation is by table 11 for every codon (start codons get no special M);
    a gene with two qualifying repeats is pooled twice;
  * part 4: a place is a distinct (sequence, strand, L' start, R' start); order for ties is
    sequence order, forward before reverse, L' position, R' position; an N is a difference
    in pair comparisons too; "loci" counts loci with a pair in the band (the number with a
    differing pair is printed as an extra line).
"""
import csv
import glob
import gzip
import multiprocessing
import os
import random
import sys
from collections import Counter, defaultdict

import numpy as np

TARGETS = ("AAG", "AAGC")
WORDS = ("TTGC", "TTGA")
RULES = ("main", "strict", "loose")
COMP = str.maketrans("ACGTN", "TGCAN")

# name, rule, near, minimum length, lowest gap, highest gap, words
READINGS = [
    ("main", "main", 5000, 20, 0, 3, WORDS),
    ("rule strict", "strict", 5000, 20, 0, 3, WORDS),
    ("rule loose", "loose", 5000, 20, 0, 3, WORDS),
    ("near 3 kb", "main", 3000, 20, 0, 3, WORDS),
    ("near 8 kb", "main", 8000, 20, 0, 3, WORDS),
    ("near 10 kb", "main", 10000, 20, 0, 3, WORDS),
    ("length 15+", "main", 5000, 15, 0, 3, WORDS),
    ("length 25+", "main", 5000, 25, 0, 3, WORDS),
    ("gap 0-1", "main", 5000, 20, 0, 1, WORDS),
    ("gap -2 to 3", "main", 5000, 20, -2, 3, WORDS),
    ("gap 0-8", "main", 5000, 20, 0, 8, WORDS),
    ("gap -3 to 8", "main", 5000, 20, -3, 8, WORDS),
    ("TTGC only", "main", 5000, 20, 0, 3, ("TTGC",)),
]
KINDS = ("control", "near, half-site", "near, other", "far")
BANDS = (("0", 0, 0), ("1-3", 1, 3), ("1-9", 1, 9), ("10-30", 10, 30))

L_SEEDS = (130, 95, 55, 10)
R_SEEDS = (0, 35, 75, 120)
FLANK = 150


# ---------------------------------------------------------------- basics

def revcomp(s):
    return s.translate(COMP)[::-1]


def clean(s):
    s = s.upper()
    return "".join(ch if ch in "ACGT" else "N" for ch in s) if s.strip("ACGT") else s


def as_array(s):
    return np.frombuffer(s.encode("ascii"), dtype=np.uint8)


def primitive(u):
    n = len(u)
    return not any(n % d == 0 and u == u[:d] * (n // d) for d in range(1, n))


_class_cache = {}


def class_of(unit):
    """(class, orientation) of a unit."""
    got = _class_cache.get(unit)
    if got is None:
        rc = revcomp(unit)
        fwd = {unit[i:] + unit[:i] for i in range(len(unit))}
        rev = {rc[i:] + rc[:i] for i in range(len(rc))}
        c = min(fwd | rev)
        got = (c, "b" if (c in fwd and c in rev) else ("+" if c in fwd else "-"))
        _class_cache[unit] = got
    return got


def find_repeats(s):
    """List of (start, end, period, unit), sorted."""
    a = as_array(s)
    n = len(a)
    not_n = a != ord("N")
    out = []
    for p in range(2, 13):
        if n <= p:
            break
        eq = (a[:-p] == a[p:]) & not_n[:-p]
        edge = np.zeros(len(eq) + 2, dtype=np.int8)
        edge[1:-1] = eq
        d = np.diff(edge)
        starts = np.flatnonzero(d == 1)
        ends = np.flatnonzero(d == -1) + p
        keep = (ends - starts) >= max(15, 2 * p)
        for st, en in zip(starts[keep].tolist(), ends[keep].tolist()):
            unit = s[st:st + p]
            if primitive(unit):
                out.append((st, en, p, unit))
    out.sort()
    return out


def half_sites(s, start, end, orient):
    """List of (gap, word), gap from -3 to 8, sorted by gap."""
    if orient == "-":
        flank = revcomp(s[end:end + 60])
        run = revcomp(s[start:end])
    else:
        flank = s[max(0, start - 60):start]
        run = s[start:end]
    reading = flank + run
    rs = len(flank)
    out = []
    for gap in range(-3, 9):
        w = rs - gap - 4
        if w < 0:
            continue
        word = reading[w:w + 4]
        if word in WORDS:
            out.append((gap, word))
    return out


def has_site(sites, lo, hi, words):
    return any(lo <= g <= hi and w in words for g, w in sites)


def distance(start, end, copies):
    """copies: list of (begin, end) 1-based inclusive; smallest distance or None."""
    best = None
    for b, e in copies:
        d = max(0, (b - 1) - end, start - e)
        if best is None or d < best:
            best = d
    return best


def passes(rule_of_copy, rule):
    if rule == "loose":
        return True
    if rule == "strict":
        return rule_of_copy == "strict"
    return rule_of_copy in ("strict", "main")


def coding_region(n, start, end, orient):
    # CHOICE: clipped at the sequence ends.
    if orient == "-":
        return start, min(n, end + 7)
    return max(0, start - 7), end


def coding_status(region, genes):
    """genes: list of dicts with 0-based half-open b, e."""
    a, z = region
    overlap = False
    for g in genes:
        if g["b"] <= a and g["e"] >= z:
            return "coding"
        if g["b"] < z and g["e"] > a:
            overlap = True
    return "partial" if overlap else "noncoding"


# ---------------------------------------------------------------- part 3

def _codon_table():
    bases = "TCAG"
    aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    return {a + b + c: aas[16 * i + 4 * j + k]
            for i, a in enumerate(bases)
            for j, b in enumerate(bases)
            for k, c in enumerate(bases)}


CODONS = _codon_table()


def codon_before_alanine(s, start, end, orient, genes):
    """None, or (ends_TT, other_synonymous_ending_TT, other_synonymous)."""
    a, z = coding_region(len(s), start, end, orient)
    best, best_shared = None, -1
    for g in genes:
        if (g["b"] <= a and g["e"] >= z and g["partial_begin"] == 0 and g["partial_end"] == 0
                and (g["e"] - g["b"]) % 3 == 0 and g["strand"] == orient):
            shared = min(end, g["e"]) - max(start, g["b"])
            if shared > best_shared:  # CHOICE: ties go to the first in the file
                best, best_shared = g, shared
    if best is None:
        return None
    seq = s[best["b"]:best["e"]]
    if best["strand"] == "-":
        seq = revcomp(seq)
        rs, re_ = best["e"] - end, best["e"] - start
    else:
        rs, re_ = start - best["b"], end - best["b"]
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    k = next((k for k in range(len(codons))
              if 3 * k >= rs and 3 * k + 3 <= re_ and codons[k] == "GAA"), None)
    if k is None or k < 2 or not codons[k - 1].startswith("GC"):
        return None
    cod = codons[k - 2]
    aa = CODONS.get(cod)
    others = [c for i, c in enumerate(codons) if i != k - 2 and aa is not None and CODONS.get(c) == aa]
    return cod.endswith("TT"), sum(c.endswith("TT") for c in others), len(others)


# ---------------------------------------------------------------- input

def read_table(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def read_genome(data_dir, acc):
    paths = glob.glob(os.path.join(glob.escape(os.path.join(data_dir, "genomes", acc)), "*_genomic.fna.gz"))
    if len(paths) != 1:
        raise RuntimeError("%s: expected one genome file, found %d" % (acc, len(paths)))
    seqs, name, parts = [], None, []
    with gzip.open(paths[0], "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs.append((name, clean("".join(parts))))
                name, parts = (line[1:].split() or [""])[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        seqs.append((name, clean("".join(parts))))
    return seqs


def read_genes(data_dir, acc):
    out = defaultdict(list)
    with gzip.open(os.path.join(data_dir, "work", acc, "genes.tsv.gz"), "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            out[r["contig"]].append({
                "b": int(r["begin"]) - 1, "e": int(r["end"]), "strand": r["strand"],
                "partial_begin": int(r["partial_begin"]), "partial_end": int(r["partial_end"])})
    return out


def copies_by_rule(rows):
    """rows of one genome -> {rule: {contig: [(begin, end)]}}."""
    out = {r: defaultdict(list) for r in RULES}
    for row in rows:
        for rule in RULES:
            if passes(row["rule"], rule):
                out[rule][row["contig"]].append((int(row["begin"]), int(row["end"])))
    return out


def group_of(rows, rule):
    if not rows:
        return "control"
    return "gene" if any(passes(r["rule"], rule) for r in rows) else "fragment"


# ---------------------------------------------------------------- parts 1-3 per genome

def analyse(seqs, genes, rows):
    """Returns (target repeats, other repeats of length 20+, part 3 results)."""
    copies = copies_by_rule(rows)
    targets, others, codon = [], [], []
    is_gene = group_of(rows, "main") == "gene"
    for contig, s in seqs:
        cg = genes.get(contig, [])
        for start, end, p, unit in find_repeats(s):
            cls, orient = class_of(unit)
            length = end - start
            if cls not in TARGETS:
                if length >= 20:
                    site = has_site(half_sites(s, start, end, orient), 0, 3, WORDS)
                    others.append(site)
                continue
            rec = {
                "contig": contig, "start": start, "end": end, "length": length, "unit": unit,
                "class": cls, "orient": orient, "sites": half_sites(s, start, end, orient),
                "status": coding_status(coding_region(len(s), start, end, orient), cg)}
            for rule in RULES:
                rec["distance_" + rule] = distance(start, end, copies[rule].get(contig, []))
            targets.append(rec)
            d = rec["distance_main"]
            if (is_gene and cls == "AAG" and length >= 20 and d is not None and d <= 3000
                    and rec["status"] == "coding"):
                got = codon_before_alanine(s, start, end, orient, cg)
                if got is not None:
                    codon.append(got)
    return targets, others, codon


def genome_task(args):
    data_dir, acc, rows = args
    return (acc,) + analyse(read_genome(data_dir, acc), read_genes(data_dir, acc), rows)


def count(results, gene_rows):
    """results: list of (acc, targets, others, codon). Returns list of (name, value)."""
    out = []

    def emit(name, value):
        out.append((name, value))

    for name, rule, near, minlen, lo, hi, words in READINGS:
        c = Counter()
        split = Counter()
        for acc, targets, others, _ in results:
            group = group_of(gene_rows.get(acc, []), rule)
            c[group + "_genomes"] += 1
            flags = set()
            for r in targets:
                if r["length"] < minlen or group == "fragment":
                    continue
                site = has_site(r["sites"], lo, hi, words)
                if group == "control":
                    cat = "control"
                else:
                    d = r["distance_" + rule]
                    cat = "near" if d is not None and d <= near else "far"
                c[cat + "_repeats"] += 1
                c[cat + "_repeats_with_site"] += site
                flags.add(cat)
                for key in ("coding:" + r["status"], "class:" + r["class"]):
                    split[cat + "_repeats." + key] += 1
                    split[cat + "_repeats_with_site." + key] += site
            c["gene_genomes_with_near_repeat"] += "near" in flags
            c["control_genomes_with_repeat"] += "control" in flags
        for f in ("gene_genomes", "control_genomes", "fragment_genomes", "gene_genomes_with_near_repeat",
                  "near_repeats", "near_repeats_with_site", "far_repeats", "far_repeats_with_site",
                  "control_genomes_with_repeat", "control_repeats", "control_repeats_with_site"):
            emit("%s.%s" % (name, f), c[f])
        if name == "main":
            for cat in ("near", "far", "control"):
                for key in ("coding:coding", "coding:partial", "coding:noncoding", "class:AAG", "class:AAGC"):
                    for suffix in ("_repeats.", "_repeats_with_site."):
                        emit("main.%s%s%s" % (cat, suffix, key), split[cat + suffix + key])

    # CHOICE: "every other class" is read as all other classes pooled.
    other = Counter()
    for acc, _, others, _ in results:
        group = group_of(gene_rows.get(acc, []), "main")
        for site in others:
            other[(group, "repeats")] += 1
            other[(group, "repeats_with_site")] += site
    for group in ("gene", "fragment", "control"):
        for f in ("repeats", "repeats_with_site"):
            emit("other_classes.%s.%s" % (group, f), other[(group, f)])

    codon = [x for res in results for x in res[3]]
    emit("codon_before_alanine.repeats", len(codon))
    emit("codon_before_alanine.ends_TT", sum(x[0] for x in codon))
    emit("codon_before_alanine.other_synonymous_end_TT", sum(x[1] for x in codon))
    emit("codon_before_alanine.other_synonymous", sum(x[2] for x in codon))
    return out


# ---------------------------------------------------------------- part 4

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    _CODE[_ch] = _i


def encode_word(word):
    v = 0
    for ch in word:
        v = v * 4 + "ACGT".index(ch)
    return v


class Target:
    """A genome to search: sequence 1 forward, sequence 1 reverse, sequence 2 forward, ..."""

    def __init__(self, seqs):
        parts, starts, ends, pos = [], [], [], 0
        for _, s in seqs:
            for t in (s, revcomp(s)):
                parts.append(t)
                starts.append(pos)
                ends.append(pos + len(t))
                pos += len(t) + 1
        self.text = "N".join(parts) + "N"
        self.arr = as_array(self.text)
        self.starts = np.array(starts, dtype=np.int64)
        self.ends = np.array(ends, dtype=np.int64)

    def seed_positions(self, wanted):
        """wanted: sorted unique int64 codes. Returns {code: [positions]} for 20-letter words."""
        found = defaultdict(list)
        if len(wanted) == 0:
            return found
        step = 1 << 20
        base = _CODE[self.arr]
        for lo in range(0, max(0, len(base) - 19), step):
            chunk = base[lo:lo + step + 19]
            n = len(chunk) - 19
            code = np.zeros(n, dtype=np.int64)
            bad = np.zeros(n, dtype=bool)
            for i in range(20):
                col = chunk[i:i + n]
                code <<= 2
                code |= col & 3
                bad |= col == 4
            idx = np.searchsorted(wanted, code)
            idx[idx == len(wanted)] = 0
            hit = np.flatnonzero((wanted[idx] == code) & ~bad)
            for p, c in zip(hit.tolist(), code[hit].tolist()):
                found[c].append(lo + p)
        return found

    def candidates(self, flank, offsets, found):
        """Sorted starts of 150-letter stretches with a seed hit and at most 30 differences."""
        cand = set()
        for off in offsets:
            for p in found.get(encode_word(flank[off:off + 20]), ()):
                cand.add(p - off)
        if not cand:
            return []
        c = np.array(sorted(cand), dtype=np.int64)
        seg = np.searchsorted(self.starts, c, side="right") - 1
        ok = (seg >= 0) & (c + FLANK <= self.ends[np.maximum(seg, 0)])
        c, seg = c[ok], seg[ok]
        if len(c) == 0:
            return []
        windows = self.arr[c[:, None] + np.arange(FLANK)]
        diffs = (windows != as_array(flank)).sum(axis=1)
        keep = diffs <= 30
        return list(zip(c[keep].tolist(), diffs[keep].tolist(), seg[keep].tolist()))

    def search(self, left, right, found):
        """(number of places, (L', repeat, R') of the best one) or None."""
        lc = self.candidates(left, L_SEEDS, found)
        if not lc:
            return None
        rc = self.candidates(right, R_SEEDS, found)
        if not rc:
            return None
        rpos = np.array([x[0] for x in rc], dtype=np.int64)
        places, best = 0, None
        for lp, ld, lseg in lc:
            i = int(np.searchsorted(rpos, lp + FLANK, side="left"))
            j = int(np.searchsorted(rpos, lp + FLANK + 1500, side="right"))
            for rp, rd, rseg in rc[i:j]:
                if rseg != lseg or ld + rd > 30:
                    continue
                places += 1
                if best is None or ld + rd < best[0]:
                    best = (ld + rd, lp, rp)
        if best is None:
            return None
        _, lp, rp = best
        t = self.text
        return places, (t[lp:lp + FLANK], t[lp + FLANK:rp], t[rp:rp + FLANK])


def is_pure(repeat, p, cls):
    if len(repeat) < p or "N" in repeat or repeat[p:] != repeat[:-p]:
        return False
    return class_of(repeat[:p])[0] == cls


def loci_of(seqs, rows, role):
    main = copies_by_rule(rows)["main"]
    loci = []
    for contig, s in seqs:
        for start, end, p, unit in find_repeats(s):
            cls, orient = class_of(unit)
            target = cls in TARGETS
            d = distance(start, end, main.get(contig, []))
            near = d is not None and d <= 10000
            if not (target or (role == "gene" and near)):
                continue
            if start < FLANK or end + FLANK > len(s):
                continue
            left, right = s[start - FLANK:start], s[end:end + FLANK]
            if "N" in left or "N" in right:
                continue
            if role == "control":
                kind = "control"
            elif near:
                site = target and has_site(half_sites(s, start, end, orient), 0, 3, WORDS)
                kind = "near, half-site" if site else "near, other"
            else:
                kind = "far"
            loci.append({"p": p, "class": cls, "kind": kind, "L": left, "R": right, "rep": s[start:end]})
    return loci


def pair_diff(a, b):
    return sum(x != y or x == "N" for x, y in zip(a, b))


def follow(loci, strain_genomes):
    """strain_genomes: iterable of sequence lists. Returns per locus the usable copies."""
    usable = [[(x["L"], x["rep"], x["R"])] for x in loci]
    wanted = set()
    for x in loci:
        wanted.update(encode_word(x["L"][o:o + 20]) for o in L_SEEDS)
        wanted.update(encode_word(x["R"][o:o + 20]) for o in R_SEEDS)
    wanted = np.array(sorted(wanted), dtype=np.int64)
    if not loci:
        return usable
    for seqs in strain_genomes:
        target = Target(seqs)
        found = target.seed_positions(wanted)
        for x, copies in zip(loci, usable):
            got = target.search(x["L"], x["R"], found)
            if got is not None and got[0] == 1 and is_pure(got[1][1], x["p"], x["class"]):
                copies.append(got[1])
    return usable


def pair_stats(loci, usable):
    """Counter keyed by (kind, band, field)."""
    c = Counter()
    for x, copies in zip(loci, usable):
        seen, seen_differ = set(), set()
        for i in range(len(copies)):
            for j in range(i + 1, len(copies)):
                a, b = copies[i], copies[j]
                if len(a[1]) + len(b[1]) < 36:
                    continue
                mm = pair_diff(a[0], b[0]) + pair_diff(a[2], b[2])
                differs = len(a[1]) != len(b[1])
                for band, lo, hi in BANDS:
                    if lo <= mm <= hi:
                        c[(x["kind"], band, "pairs")] += 1
                        c[(x["kind"], band, "differ")] += differs
                        seen.add(band)
                        if differs:
                            seen_differ.add(band)
        for band in seen:
            c[(x["kind"], band, "loci")] += 1
        for band in seen_differ:
            c[(x["kind"], band, "loci_with_differing_pair")] += 1
    return c


def species_task(args):
    data_dir, rep, role, strains, rows = args
    loci = loci_of(read_genome(data_dir, rep), rows, role)
    usable = follow(loci, (read_genome(data_dir, a) for a in strains))
    return pair_stats(loci, usable)


# ---------------------------------------------------------------- run

def run(list_path, data_dir, genes_path, strains_path, out_path, workers):
    accessions = [r["accession"] for r in read_table(list_path)]
    gene_rows = defaultdict(list)
    for r in read_table(genes_path):
        gene_rows[r["accession"]].append(
            {k: r[k] for k in ("contig", "gene", "begin", "end", "strand", "rule")})
    species = {}
    for r in read_table(strains_path):
        rep = r["representative"]
        role, strains = species.setdefault(rep, (r["role"], []))
        if role != r["role"] or role not in ("gene", "control"):
            raise RuntimeError("unexpected role for %s: %s" % (rep, r["role"]))
        if r["accession"] != rep and r["accession"] not in strains:
            strains.append(r["accession"])

    total = Counter()
    with multiprocessing.Pool(workers) as pool:
        results = pool.map(genome_task, [(data_dir, a, gene_rows.get(a, [])) for a in accessions], chunksize=1)
        tasks = [(data_dir, rep, role, strains, gene_rows.get(rep, []))
                 for rep, (role, strains) in species.items()]
        for c in pool.imap_unordered(species_task, tasks, chunksize=1):
            total.update(c)

    for name, value in count(results, gene_rows):
        print("%s\t%s" % (name, value))
    for kind in KINDS:
        for band, _, _ in BANDS:
            for f in ("pairs", "differ", "loci", "loci_with_differing_pair"):
                print("copies.%s.mismatches %s.%s\t%d" % (kind, band, f, total[(kind, band, f)]))

    with open(out_path, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\tcontig\tstart\tend\tlength\tunit\tclass\torientation\thalf_sites\t"
                 "distance_main\tdistance_strict\tdistance_loose\tcoding\n")
        for acc, targets, _, _ in results:
            for r in targets:
                d = ["" if r["distance_" + k] is None else str(r["distance_" + k]) for k in RULES]
                fh.write("\t".join([
                    acc, r["contig"], str(r["start"]), str(r["end"]), str(r["length"]), r["unit"],
                    r["class"], r["orient"], ",".join("%d:%s" % x for x in r["sites"]),
                    d[0], d[1], d[2], r["status"]]) + "\n")


# ---------------------------------------------------------------- selftest

def selftest():
    rng = random.Random(1)

    def junk(n, letters="ACGT"):
        return "".join(rng.choice(letters) for _ in range(n))

    def only(s):
        return [(a, z, u) for a, z, _, u in find_repeats(s)]

    # class and orientation
    for u in ("GAA", "AGA", "AAG"):
        assert class_of(u) == ("AAG", "+"), u
    for u in ("TTC", "TCT", "CTT"):
        assert class_of(u) == ("AAG", "-"), u
    assert class_of("AT") == ("AT", "b")
    assert class_of("GCAA") == ("AAGC", "+")
    assert not primitive("ACAC") and not primitive("AAA") and primitive("AAC")

    # repeats on each strand, at the very start and very end
    run = "GAA" * 7
    assert only(run + "CCC") == [(0, 21, "GAA")]
    assert only("CCC" + run) == [(3, 24, "GAA")]
    assert only(run) == [(0, 21, "GAA")]
    assert only("AA" + "TTC" * 7 + "GG") == [(2, 23, "TTC")]

    # half-sites: gaps 0, 1, 3, 4, -2; on both strands
    for gap in (0, 1, 3, 4):
        s = "CCCC" + "TTGC" + "C" * gap + run + "CCCC"
        start = 8 + gap
        assert (start, start + 21, "GAA") in only(s)
        assert half_sites(s, start, start + 21, "+") == [(gap, "TTGC")], gap
        r = revcomp(s)
        a, z = len(s) - start - 21, len(s) - start
        assert class_of(r[a:a + 3]) == ("AAG", "-")
        assert half_sites(r, a, z, "-") == [(gap, "TTGC")], gap
    s = "CCCCTT" + run + "CCCC"
    assert (6, 27, "GAA") in only(s)
    assert half_sites(s, 6, 27, "+") == [(-2, "TTGA")]
    assert half_sites(revcomp(s), 4, 25, "-") == [(-2, "TTGA")]
    # a half-site needing letters before the sequence start does not exist
    assert half_sites("GC" + run, 2, 23, "+") == []
    assert has_site([(4, "TTGC")], 0, 8, WORDS) and not has_site([(4, "TTGC")], 0, 3, WORDS)
    assert not has_site([(0, "TTGA")], 0, 3, ("TTGC",))

    # N inside a repeat breaks it; N never equals N
    assert only("GAAGAAGAAGANGAAGAAGAAG") == []
    assert only("N" * 40) == []
    got = only("GAA" * 5 + "N" + "GAA" * 5)
    assert got == [(0, 15, "GAA"), (16, 31, "GAA")]

    # long periods need two full units
    unit = "ACGGTCATTGCA"
    assert only(unit + unit[:6]) == []
    assert only(unit + unit[:11]) == []
    assert only(unit * 2) == [(0, 24, unit)]

    # gene distance on both sides
    assert distance(100, 120, [(121, 200)]) == 0
    assert distance(100, 120, [(124, 200)]) == 3
    assert distance(100, 120, [(1, 100)]) == 0
    assert distance(100, 120, [(1, 90)]) == 10
    assert distance(100, 120, [(110, 200), (1, 50)]) == 0
    assert distance(100, 120, []) is None

    # coding status
    g = [{"b": 10, "e": 100}]
    assert coding_status(coding_region(200, 20, 50, "+"), g) == "coding"
    assert coding_status(coding_region(200, 16, 50, "+"), g) == "partial"
    assert coding_status(coding_region(200, 80, 94, "-"), g) == "partial"
    assert coding_status(coding_region(200, 120, 150, "+"), g) == "noncoding"

    # codon before the alanine, both gene strands
    cds = "ATG" + "CTT" + "CTG" + "CTT" + "GCA" + "GAA" * 7 + "TAA"
    gene = {"b": 5, "e": 5 + len(cds), "strand": "+", "partial_begin": 0, "partial_end": 0}
    s = "CCCCC" + cds + "CCCCC"
    st = 5 + 15
    assert codon_before_alanine(s, st, st + 21, "+", [gene]) == (True, 1, 2)
    r = revcomp(s)
    gene_r = dict(gene, b=len(s) - gene["e"], e=len(s) - gene["b"], strand="-")
    assert codon_before_alanine(r, len(s) - st - 21, len(s) - st, "-", [gene_r]) == (True, 1, 2)

    # a locus copy on the reverse strand with a few flank differences
    left, right = junk(150), junk(150)
    rep_run, other_run = "GAA" * 7, "GAA" * 9

    def mutate(x, where):
        x = list(x)
        for i in where:
            x[i] = "A" if x[i] != "A" else "C"
        return "".join(x)

    lm, rm = mutate(left, (3, 70, 149)), mutate(right, (25, 100))
    strain = revcomp(junk(300) + lm + other_run + rm + junk(300))
    target = Target([("a", junk(500)), ("b", strain)])
    wanted = np.array(sorted({encode_word(f[o:o + 20]) for f, offs in ((left, L_SEEDS), (right, R_SEEDS))
                              for o in offs}), dtype=np.int64)
    places, (l2, mid, r2) = target.search(left, right, target.seed_positions(wanted))
    assert places == 1 and (l2, mid, r2) == (lm, other_run, rm)
    assert pair_diff(left, l2) + pair_diff(right, r2) == 5
    assert is_pure(mid, 3, "AAG") and not is_pure(mid + "T", 3, "AAG") and not is_pure("GA", 3, "AAG")
    loci = [{"p": 3, "class": "AAG", "kind": "far", "L": left, "R": right, "rep": rep_run}]
    c = pair_stats(loci, follow(loci, [[("b", strain)]]))
    assert c[("far", "1-9", "pairs")] == 1 and c[("far", "1-9", "differ")] == 1
    assert c[("far", "1-3", "pairs")] == 0 and c[("far", "1-9", "loci")] == 1
    # two places: excluded from pairs
    c = pair_stats(loci, follow(loci, [[("b", strain), ("c", strain)]]))
    assert not c

    # whole-genome pass: far/near, groups
    seq = "C" * 10 + "TTGC" + run + "C" * 30
    rows = [{"contig": "x", "gene": "1", "begin": "40", "end": "60", "strand": "+", "rule": "loose"}]
    targets, _, _ = analyse([("x", seq)], {}, rows)
    assert len(targets) == 1 and targets[0]["distance_main"] is None
    assert targets[0]["distance_loose"] == 4 and group_of(rows, "main") == "fragment"
    assert group_of([], "main") == "control" and group_of(rows, "loose") == "gene"
    print("selftest passed")


def main(argv):
    if argv[:1] == ["selftest"]:
        selftest()
        return
    workers = 6
    if "--workers" in argv:
        i = argv.index("--workers")
        workers = min(6, max(1, int(argv[i + 1])))
        argv = argv[:i] + argv[i + 2:]
    if len(argv) != 6 or argv[0] != "run":
        sys.exit(__doc__)
    run(*argv[1:], workers)


if __name__ == "__main__":
    main(sys.argv[1:])
