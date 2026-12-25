"""Independent recount of repeats, arrays, gene neighbourhoods and cassette
copies, written only from the recount specification.

Run:
    python -I recount_independent.py LIST.tsv DATA_DIR GENES.tsv GROUPS.tsv RESULTS_DIR TAG

Writes RESULTS_DIR/<TAG>_recount.tsv and RESULTS_DIR/<TAG>_recount_genomes.tsv.
Needs Python 3.12 and numpy.
"""

import bisect
import csv
import gzip
import os
import sys
from concurrent.futures import ProcessPoolExecutor

# numpy's maths threads are not used here; one per process saves much memory
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

SEQS = [
    ("AAAGTTCAAATAAACG", "marine"),
    ("AAAGTTCAAATAAAGG", "marine"),
    ("AAAGTTCAATAAAACG", "marine"),
    ("AAAATCTCAAAAAACG", "chryseo"),
    ("ATAATCTCAAAAAACG", "chryseo"),
]
REP_LEN = 16
FOOT = 18
CHAIN_GAP = 4000
MIN_ARRAY = 3
GENE_WIN = 8000
ARRAY_UP = 10000
HALF_LEN = 400
HALF_FROM, HALF_TO = 60, 200
FLANK = 330
ANCHOR_LEN = 2 * FLANK + FOOT
NEXT_WIN = 320
WORD_AFTER, MIN_SHARED = 15, 30
WORD_BEFORE = 12
WORKERS = 3
HIT_BATCH = 2_000_000       # word hits expanded at once
PAIR_BATCH = 20_000         # partner anchors tested at once

CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    CODE[_b] = _i
COMP = bytes.maketrans(b"ACGTRYSWKMBDHVN", b"TGCAYRSWMKVHDBN")
PATTERNS = [CODE[np.frombuffer(s.encode(), dtype=np.uint8)] for s, _ in SEQS]


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def encode(seq):
    return CODE[np.frombuffer(seq, dtype=np.uint8)]


# ---------------------------------------------------------------- Part A

def strand_candidates(codes):
    """Matches on the given orientation: arrays (start, mismatches, seq index)."""
    empty = np.zeros(0, dtype=np.int64)
    if codes.size < FOOT:
        return empty, empty, empty
    last = codes.size - FOOT + 1
    pos = np.nonzero((codes[REP_LEN:REP_LEN + last] == 0)
                     & (codes[REP_LEN + 1:REP_LEN + 1 + last] == 3))[0]
    if pos.size == 0:
        return empty, empty, empty
    mism = np.zeros((len(PATTERNS), pos.size), dtype=np.int8)
    for k in range(REP_LEN):
        letters = codes[pos + k]
        for p, pat in enumerate(PATTERNS):
            mism[p] += letters != pat[k]
    best = np.argmin(mism, axis=0)          # first of equal minima
    low = mism[best, np.arange(pos.size)]
    keep = low <= 2
    return pos[keep], low[keep].astype(np.int64), best[keep]


def find_repeats(seq):
    """Accepted repeats of one contig: list of (start, strand, seq index),
    sorted by start. strand 0 is '+', 1 is '-'."""
    length = len(seq)
    cands = []
    for strand, text in ((0, seq), (1, revcomp(seq))):
        pos, mism, which = strand_candidates(encode(text))
        for p, m, w in zip(pos.tolist(), mism.tolist(), which.tolist()):
            start = p if strand == 0 else length - p - FOOT
            cands.append((m, start, strand, w))
    cands.sort()
    starts = []
    accepted = []
    for m, start, strand, w in cands:
        i = bisect.bisect_left(starts, start)
        if i < len(starts) and starts[i] - start < FOOT:
            continue
        if i > 0 and start - starts[i - 1] < FOOT:
            continue
        starts.insert(i, start)
        accepted.insert(i, (start, strand, w))
    return accepted


# ---------------------------------------------------------------- Part B

def find_arrays(repeats):
    """Arrays of one contig: list of (strand, [starts ascending])."""
    arrays = []
    for strand in (0, 1):
        chain = []
        for start, st, _ in repeats:
            if st != strand:
                continue
            if chain and start - chain[-1] > CHAIN_GAP:
                if len(chain) >= MIN_ARRAY:
                    arrays.append((strand, chain))
                chain = []
            chain.append(start)
        if len(chain) >= MIN_ARRAY:
            arrays.append((strand, chain))
    return arrays


# ---------------------------------------------------------------- Part C

def gene_counts(start, end, strand, repeats, starts):
    """Counts [dn_same, dn_anti, up_same, up_anti] for one gene."""
    low = (start - GENE_WIN, start)
    high = (end, end + GENE_WIN)
    down, up = (high, low) if strand == 0 else (low, high)
    out = [0, 0, 0, 0]
    for base, (a, b) in ((0, down), (2, up)):
        i = bisect.bisect_left(starts, a)
        while i < len(starts) and starts[i] + FOOT <= b:
            out[base + (0 if repeats[i][1] == strand else 1)] += 1
            i += 1
    return out


# ---------------------------------------------------------------- Part D

def upstream_stretch(strand, chain, length):
    """(a, b) of the stretch before the first repeat, or None if it leaves the
    contig."""
    if strand == 0:
        a, b = chain[0] - ARRAY_UP, chain[0]
    else:
        a, b = chain[-1] + FOOT, chain[-1] + FOOT + ARRAY_UP
    if a < 0 or b > length:
        return None
    return a, b


# ---------------------------------------------------------------- Part E

def halfsite(seq, start, end, strand):
    """(has marine match, has chryseo match), or None if not searched."""
    if strand == 0:
        if start < HALF_LEN:
            return None
        away = revcomp(seq[start - HALF_LEN:start])
    else:
        if len(seq) - end < HALF_LEN:
            return None
        # reverse complement of the reverse-complemented forward letters
        away = seq[end:end + HALF_LEN]
    codes = encode(away[HALF_FROM:HALF_TO])
    windows = np.lib.stride_tricks.sliding_window_view(codes, REP_LEN)
    found = {"marine": False, "chryseo": False}
    for pat, (_, cls) in zip(PATTERNS, SEQS):
        if np.any((windows != pat).sum(axis=1) <= 3):
            found[cls] = True
    return found["marine"], found["chryseo"]


# ---------------------------------------------------------------- Part F

def anchor_of(seq, start, strand):
    """The 678 letters in reading direction if the anchor is usable, else None."""
    if start < FLANK or start + FOOT + FLANK > len(seq):
        return None
    text = seq[start - FLANK:start + FOOT + FLANK]
    if strand == 1:
        text = revcomp(text)
    before, after = windows_of(text)
    if before.translate(None, b"ACGT") or after.translate(None, b"ACGT"):
        return None
    return text


def windows_of(text):
    first = FLANK                  # index of the repeat's first letter
    past_at = FLANK + FOOT         # index of the first letter after the AT
    before = text[first - 300:first - 100]
    after = text[past_at + 100:past_at + 300]
    return before, after


def has_next(repeats, starts, start, strand):
    """Is there a repeat overlapping the 320 letters after this one's AT?"""
    if strand == 0:
        a, b = start + FOOT, start + FOOT + NEXT_WIN
    else:
        a, b = start - NEXT_WIN, start
    i = bisect.bisect_right(starts, a - FOOT)   # first with start+FOOT > a
    return i < len(starts) and starts[i] < b


def word_codes(codes, k):
    """2-bit packed words of length k; codes is (n, L) of values 0..3."""
    out = np.zeros((codes.shape[0], codes.shape[1] - k + 1), dtype=np.int64)
    for j in range(k):
        out <<= 2
        out |= codes[:, j:j + out.shape[1]]
    return out


def count_hits(keys, i, lo, sizes, w):
    """(j * 2w + offset difference + w, number of shared words) for anchor i.
    Hits are expanded in batches, so memory does not grow with bucket size."""
    ends = np.cumsum(sizes)
    total = int(ends[-1])
    span = 2 * w
    codes, counts = [], []
    for first in range(0, total, HIT_BATCH):
        rank = np.arange(first, min(first + HIT_BATCH, total))
        a = np.searchsorted(ends, rank, side="right")   # word offset in i
        hit = keys[lo[a] + rank - (ends[a] - sizes[a])]
        code = ((hit >> 8) & 0xFFFFFF) * span + a - (hit & 255) + w
        code, count = np.unique(code, return_counts=True)
        codes.append(code)
        counts.append(count)
    if len(codes) == 1:
        return codes[0], counts[0]
    code, back = np.unique(np.concatenate(codes), return_inverse=True)
    return code, np.bincount(back, weights=np.concatenate(counts))


def matching_pairs(after_words):
    """Yields (i, ascending array of j > i that match i)."""
    n, w = after_words.shape
    assert n < 1 << 24 and w <= 256
    # one sorted integer per word occurrence: word, anchor, offset
    keys = after_words << 32
    keys |= np.arange(n, dtype=np.int64)[:, None] << 8
    keys |= np.arange(w, dtype=np.int64)[None, :]
    keys = keys.ravel()
    keys.sort()
    for i in range(n):
        words = after_words[i] << 32
        lo = np.searchsorted(keys, words | ((i + 1) << 8), side="left")
        sizes = np.searchsorted(keys, words + (1 << 32), side="left") - lo
        if int(sizes.sum()) < MIN_SHARED:
            continue
        code, count = count_hits(keys, i, lo, sizes, w)
        js = np.unique(code[count >= MIN_SHARED] // (2 * w))
        if js.size:
            yield i, js


def keep_anchor(store, anchor):
    """Add one anchor to the unique store: 678 letters -> [sort key, set of
    accessions]. The smallest sort key is the unique anchor."""
    key, text = anchor[:4], anchor[4]
    entry = store.get(text)
    if entry is None:
        store[text] = [key, {key[0]}]
    else:
        entry[0] = min(entry[0], key)
        entry[1].add(key[0])


def cassette_stats(anchors):
    """anchors: iterable of (accession, contig, start, strand, text)."""
    store = {}
    for anchor in anchors:
        keep_anchor(store, anchor)
    return family_stats(store)


def family_stats(store):
    texts = sorted(store, key=lambda t: store[t][0])
    res = dict.fromkeys(
        ["anchors", "families2", "families_pair", "pairs",
         "first_equal_before", "first_compared_before",
         "first_equal_after", "first_compared_after"], 0)
    n = len(texts)
    res["anchors"] = n
    if n == 0:
        return res

    # accession number if all copies are from one genome, else -1
    numbers = {}
    single = np.array(
        [numbers.setdefault(next(iter(store[t][1])), len(numbers))
         if len(store[t][1]) == 1 else -1 for t in texts], dtype=np.int64)

    before = encode(b"".join(windows_of(t)[0] for t in texts)).reshape(n, -1)
    before_words = word_codes(before, WORD_BEFORE).astype(np.int32)
    del before
    after = encode(b"".join(windows_of(t)[1] for t in texts)).reshape(n, -1)
    after_words = word_codes(after, WORD_AFTER)
    del after

    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    mine = np.zeros(4 ** WORD_BEFORE, dtype=bool)   # words of anchor i
    qualifying = []          # one (i, first j, count) per anchor i
    for i, js in matching_pairs(after_words):
        ri = find(i)
        for j in js.tolist():
            rj = find(j)
            if ri != rj:
                parent[rj] = ri
        if single[i] >= 0:
            js = js[single[js] != single[i]]
        mine[before_words[i]] = True
        count, first = 0, None
        for k in range(0, js.size, PAIR_BATCH):
            part = js[k:k + PAIR_BATCH]
            good = part[~mine[before_words[part]].any(axis=1)]
            if good.size:
                count += good.size
                if first is None:
                    first = int(good[0])
        mine[before_words[i]] = False
        if count:
            qualifying.append((i, first, count))

    sizes = {}
    for x in range(n):
        r = find(x)
        sizes[r] = sizes.get(r, 0) + 1
    res["families2"] = sum(1 for v in sizes.values() if v >= 2)

    firsts = {}
    for i, j, count in qualifying:      # i ascending
        res["pairs"] += count
        firsts.setdefault(find(i), (i, j))
    res["families_pair"] = len(firsts)

    past_at = FLANK + FOOT
    for i, j in firsts.values():
        a, b = texts[i], texts[j]
        for name, sl in (("before", slice(FLANK - 10, FLANK)),
                         ("after", slice(past_at, past_at + 7))):
            for x, y in zip(a[sl], b[sl]):
                if x in b"ACGT" and y in b"ACGT":
                    res["first_compared_" + name] += 1
                    res["first_equal_" + name] += x == y
    return res


# ---------------------------------------------------------------- per genome

def read_fasta(path):
    contigs = {}
    name, parts = None, []
    with gzip.open(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    contigs[name] = b"".join(parts).upper()
                fields = line[1:].split()
                name = fields[0].decode() if fields else ""
                parts = []
            else:
                parts.append(line.strip())
    if name is not None:
        contigs[name] = b"".join(parts).upper()
    return contigs


def genome_file(data_dir, accession):
    folder = os.path.join(data_dir, "genomes", accession)
    if not os.path.isdir(folder):
        return None
    files = [f for f in os.listdir(folder) if f.endswith("_genomic.fna.gz")]
    return os.path.join(folder, files[0]) if len(files) == 1 else None


def analyse(accession, contigs, genes):
    """genes: list of (contig, start, end, strand, assoc, label)."""
    out = {"accession": accession, "repeats": 0, "repeats_marine": 0,
           "repeats_chryseo": 0, "arrays": 0, "repeats_in_arrays": 0}
    tot = {}

    def add(key, value=1):
        tot[key] = tot.get(key, 0) + value

    marine_all, marine_end = [], []
    by_contig = {}
    for g in genes:
        by_contig.setdefault(g[0], []).append(g)

    for contig, seq in contigs.items():
        repeats = find_repeats(seq)
        starts = [r[0] for r in repeats]
        arrays = find_arrays(repeats)
        in_array = {s for _, chain in arrays for s in chain}
        out["repeats"] += len(repeats)
        out["arrays"] += len(arrays)
        out["repeats_in_arrays"] += len(in_array)

        for start, strand, w in repeats:
            cls = SEQS[w][1]
            out["repeats_" + cls] += 1
            if cls != "marine":
                continue
            text = anchor_of(seq, start, strand)
            if text is None:
                continue
            anchor = (accession, contig, start, strand, text)
            marine_all.append(anchor)
            if start in in_array and not has_next(repeats, starts, start, strand):
                marine_end.append(anchor)

        mine = by_contig.get(contig, [])
        for strand, chain in arrays:
            stretch = upstream_stretch(strand, chain, len(seq))
            if stretch is None:
                continue
            add("arrays_assessed")
            a, b = stretch
            if any(g[1] >= a and g[2] <= b for g in mine):
                add("arrays_assessed_with_gene_upstream")

        for _, start, end, strand, assoc, label in mine:
            if start >= GENE_WIN and len(seq) - end >= GENE_WIN:
                counts = gene_counts(start, end, strand, repeats, starts)
                for s in ("all", "assoc" if assoc else "notassoc"):
                    add("loci_" + s)
                    for key, value in zip(
                            ("dn_same_", "dn_anti_", "up_same_", "up_anti_"),
                            counts):
                        add(key + s, value)
            hit = halfsite(seq, start, end, strand)
            if hit is not None:
                group = "assoc_" + label if assoc else "notassoc"
                add("halfsite_genes_" + group)
                add("halfsite_marine_" + group, int(hit[0]))
                add("halfsite_chryseo_" + group, int(hit[1]))

    return out, tot, marine_all, marine_end


def work(task):
    accession, path, genes = task
    return analyse(accession, read_fasta(path), genes)


# ---------------------------------------------------------------- main

def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t",
                                   quoting=csv.QUOTE_NONE))


def output_keys():
    keys = ["genomes", "repeats", "repeats_marine", "repeats_chryseo", "arrays",
            "repeats_in_arrays", "genomes_with_arrays"]
    for s in ("all", "assoc", "notassoc"):
        keys += [p + s for p in ("loci_", "dn_same_", "dn_anti_",
                                 "up_same_", "up_anti_")]
    keys += ["arrays_assessed", "arrays_assessed_with_gene_upstream"]
    for g in ("assoc_marine", "assoc_chryseo", "assoc_other", "notassoc"):
        keys += [p + g for p in ("halfsite_genes_", "halfsite_marine_",
                                 "halfsite_chryseo_")]
    for x in ("marine_all", "marine_arrays_no_next"):
        keys += [p + x for p in (
            "anchors_", "families2_", "families_pair_", "pairs_",
            "first_equal_before_", "first_compared_before_",
            "first_equal_after_", "first_compared_after_")]
    return keys


def main(argv):
    if len(argv) != 6:
        sys.exit(__doc__)
    list_path, data_dir, genes_path, groups_path, results_dir, tag = argv

    accessions = list(dict.fromkeys(
        row["accession"] for row in read_tsv(list_path)))
    groups = {(r["accession"], r["gene"]):
              (r["array_associated"] == "1", r["label"])
              for r in read_tsv(groups_path)}
    genes = {}
    for r in read_tsv(genes_path):
        if r["intact"] != "1":
            continue
        assoc, label = groups[(r["accession"], r["gene"])]
        genes.setdefault(r["accession"], []).append(
            (r["contig"], int(r["start"]), int(r["end"]),
             0 if r["strand"] == "+" else 1, assoc, label))

    tasks, skipped = [], []
    for acc in accessions:
        path = genome_file(data_dir, acc)
        if path is None:
            skipped.append(acc)
        else:
            tasks.append((acc, path, genes.get(acc, [])))
    if skipped:
        print("skipped (no genome file):", len(skipped), file=sys.stderr)

    total = dict.fromkeys(output_keys(), 0)
    rows, store_all, store_end = [], {}, {}
    columns = ["accession", "repeats", "repeats_marine", "repeats_chryseo",
               "arrays", "repeats_in_arrays"]
    with ProcessPoolExecutor(max_workers=WORKERS) as pool:
        for out, tot, marine_all, marine_end in pool.map(work, tasks):
            rows.append(out)
            total["genomes"] += 1
            total["genomes_with_arrays"] += out["arrays"] > 0
            for key in columns[1:]:
                total[key] += out[key]
            for key, value in tot.items():
                total[key] += value
            for anchor in marine_all:
                keep_anchor(store_all, anchor)
            for anchor in marine_end:
                keep_anchor(store_end, anchor)

    for name, store in (("marine_all", store_all),
                        ("marine_arrays_no_next", store_end)):
        for key, value in family_stats(store).items():
            total[key + "_" + name] = value

    os.makedirs(results_dir, exist_ok=True)
    with open(os.path.join(results_dir, tag + "_recount.tsv"), "w",
              newline="\n") as handle:
        handle.write("key\tvalue\n")
        for key in output_keys():
            handle.write(f"{key}\t{int(total[key])}\n")
    with open(os.path.join(results_dir, tag + "_recount_genomes.tsv"), "w",
              newline="\n") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[c]) for c in columns) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
