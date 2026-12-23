"""Independent re-count for cc237, written from recount_spec.md only.

Usage (always with python -I):
  recount_independent.py selftest
  recount_independent.py scan LIST.tsv DATA_DIR OUT.tsv
  recount_independent.py species SPECIES_SETS.tsv DATA_DIR "Species name" OUT_PREFIX
  recount_independent.py extra SPECIES_SETS.tsv DATA_DIR "Species name" OUT_PREFIX
  recount_independent.py pool SPECIES_SLOPES.tsv OUT.tsv
  recount_independent.py outgroup SPECIES_SETS.tsv DATA_DIR "Species name" OUT_PREFIX OUT1 OUT2
"""

import csv
import glob
import gzip
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

BAD = 4  # code of an invalid letter (also "uncalled" in CALLS)
K = 21
LETTERS = "ACGT"

# byte -> code
LUT = np.full(256, BAD, dtype=np.uint8)
for _i, _c in enumerate(LETTERS):
    LUT[ord(_c)] = _i
    LUT[ord(_c.lower())] = _i


def encode(seq_bytes):
    return LUT[np.frombuffer(seq_bytes, dtype=np.uint8)]


# --------------------------------------------------------------------------
# input
# --------------------------------------------------------------------------

def find_genome(data_dir, acc):
    folder = os.path.join(data_dir, "genomes", acc)
    hits = glob.glob(os.path.join(glob.escape(folder), "*_genomic.fna.gz"))
    if not hits:
        return None
    if len(hits) > 1:
        raise RuntimeError("more than one sequence file for " + acc)
    return hits[0]


def read_fasta(path):
    """Return a list of (name, code array) in file order."""
    contigs = []
    name, parts = None, []
    with gzip.open(path, "rb") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(b">"):
                if name is not None:
                    contigs.append((name, encode(b"".join(parts))))
                words = line[1:].split()
                name = words[0].decode("utf-8", "replace") if words else ""
                parts = []
            elif line:
                parts.append(line)
    if name is not None:
        contigs.append((name, encode(b"".join(parts))))
    return contigs


def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# --------------------------------------------------------------------------
# Part A
# --------------------------------------------------------------------------

def pair_counts(seqs, dmax):
    """valid[d] and same[b, d] for d = 0..dmax, pairs inside one contig."""
    valid = np.zeros(dmax + 1, dtype=np.int64)
    same = np.zeros((4, dmax + 1), dtype=np.int64)
    for codes in seqs:
        n = len(codes)
        ok = codes < 4
        for d in range(0, min(dmax, n - 1) + 1):
            valid[d] += np.count_nonzero(ok[:n - d] & ok[d:])
        for b in range(4):
            isb = codes == b
            for d in range(0, min(dmax, n - 1) + 1):
                same[b, d] += np.count_nonzero(isb[:n - d] & isb[d:])
    return valid, same


def smooth(v):
    """3-point mean, both ends untouched."""
    s = np.array(v, dtype=float)
    s[1:-1] = (v[:-2] + v[1:-1] + v[2:]) / 3.0
    return s


def detrend(s, lo, hi):
    """x(d) = s(d) - mean(s(d-21 .. d+21)) for d = lo..hi."""
    return np.array([s[d] - np.mean(s[d - 21:d + 22]) for d in range(lo, hi + 1)])


def hann(n):
    j = np.arange(n)
    return 0.5 - 0.5 * np.cos(2 * np.pi * (j + 1) / (n + 1))


def amplitude(x, lo, period):
    """x holds the values at lags lo, lo+1, ..."""
    n = len(x)
    h = hann(n)
    d = np.arange(lo, lo + n)
    total = np.sum(h * x * np.exp(-2j * np.pi * d / period))
    return abs(total) * 2.0 / np.sum(h)


def background_periods(n, guard):
    periods = []
    for k in range(1, n // 2):  # k = 1 .. floor(n/2) - 1
        if not (40 * k >= n and 5 * k <= n):  # 1/40 <= k/n <= 1/5
            continue
        f = k / n
        if all(abs(f - h / guard) > 3 / n for h in range(1, 7)):
            periods.append(n / k)
    return periods


def z_score(x, lo, period, guard):
    bg = np.array([amplitude(x, lo, p) for p in background_periods(len(x), guard)])
    return (amplitude(x, lo, period) - bg.mean()) / bg.std(ddof=1)


def part_a_stats(seqs):
    """seqs: all contigs of a genome (code arrays)."""
    used = [s for s in seqs if len(s) >= 5000]
    if not used:
        return None
    valid, same = pair_counts(used, 1300)
    n = valid[0]
    freq2 = (same[:, 0] / n) ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        info = np.sum(same / valid - freq2[:, None], axis=0)
    s = smooth(info)
    x_long = detrend(s, 300, 1100)
    x_short = detrend(s, 60, 250)

    grid = [(2050 + i) / 100 for i in range(201)]
    amps = [amplitude(x_long, 300, p) for p in grid]
    best = int(np.argmax(amps))  # first one on ties
    p2 = grid[best]
    a2_long = amps[best]
    a2_short = amplitude(x_short, 60, p2)
    return {
        "p2": p2,
        "a2_long": a2_long,
        "z2_long": z_score(x_long, 300, p2, p2),
        "z1_long": z_score(x_long, 300, p2 / 2, p2),
        "a2_short": a2_short,
        "ratio2": a2_long / a2_short,
    }


SCAN_COLS = ["a2_long", "z2_long", "z1_long", "a2_short", "ratio2"]


def scan_one(job):
    acc, data_dir = job
    path = find_genome(data_dir, acc)
    if path is None:
        return acc, None, "missing"
    stats = part_a_stats([c for _, c in read_fasta(path)])
    if stats is None:
        return acc, None, "no contig of length >= 5000"
    return acc, stats, ""


def cmd_scan(list_path, data_dir, out_path):
    accs = list(dict.fromkeys(row["accession"] for row in read_tsv(list_path)))
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    done = skipped = 0
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=2) as pool, \
            open(out_path, "w", encoding="utf-8", newline="\n") as out:
        out.write("accession\tp2\t" + "\t".join(SCAN_COLS) + "\n")
        for acc, stats, why in pool.map(scan_one, [(a, data_dir) for a in accs]):
            if stats is None:
                print("skipped", acc, why, flush=True)
                skipped += 1
                continue
            out.write("%s\t%.2f\t%s\n" % (
                acc, stats["p2"], "\t".join("%.6g" % stats[c] for c in SCAN_COLS)))
            out.flush()
            done += 1
            print("done", acc, "(%d, %.0f s)" % (done, time.time() - t0), flush=True)
    print("written", done, "skipped", skipped, "seconds %.0f" % (time.time() - t0))


# --------------------------------------------------------------------------
# Part B: joined coordinate and lining up
# --------------------------------------------------------------------------

def join(seqs):
    """Joined codes, contig index per position, start offset of each contig."""
    pieces, ids, offsets = [], [], []
    pos = 0
    sep = np.array([BAD], dtype=np.uint8)
    for i, s in enumerate(seqs):
        offsets.append(pos)
        pieces.append(s)
        pieces.append(sep)
        ids.append(np.full(len(s) + 1, i, dtype=np.int32))
        pos += len(s) + 1
    return np.concatenate(pieces), np.concatenate(ids), offsets


def unique_words(codes):
    """Canonical words that occur in exactly one window.

    Returns (sorted words, window starts, forward words)."""
    n = len(codes) - K + 1
    empty = (np.zeros(0, np.uint64), np.zeros(0, np.int64), np.zeros(0, np.uint64))
    if n <= 0:
        return empty
    nbad = np.concatenate(([0], np.cumsum(codes >= 4, dtype=np.int64)))
    starts = np.flatnonzero(nbad[K:] - nbad[:-K] == 0)
    two = (codes & 3).astype(np.uint64)  # invalid windows are dropped below
    comp = np.uint64(3) - two
    fwd = np.zeros(n, dtype=np.uint64)
    rev = np.zeros(n, dtype=np.uint64)
    for j in range(K):
        fwd |= two[j:j + n] << np.uint64(2 * (K - 1 - j))
        rev |= comp[j:j + n] << np.uint64(2 * j)  # complement, read backwards
    fwd = fwd[starts]
    canon = np.minimum(fwd, rev[starts])
    words, index, count = np.unique(canon, return_index=True, return_counts=True)
    once = count == 1
    index = index[once]
    return words[once], starts[index], fwd[index]


def line_up(ref, ref_id, ref_words, oth, oth_id):
    """Called letter of the other genome at every reference position."""
    L = len(ref)
    uncalled = np.full(L, BAD, dtype=np.uint8)
    rw, rpos, rfwd = ref_words
    ow, opos, ofwd = unique_words(oth)
    _, ia, ib = np.intersect1d(rw, ow, assume_unique=True, return_indices=True)
    if len(ia) < 2:
        return uncalled
    r = rpos[ia].astype(np.int64)
    p = opos[ib].astype(np.int64)
    same = rfwd[ia] == ofwd[ib]
    order = np.argsort(r, kind="stable")
    r, p, same = r[order], p[order], same[order]
    key = np.where(same, p - r, p + r + K - 1)

    chained = ((same[1:] == same[:-1])
               & (key[1:] == key[:-1])
               & (ref_id[r[1:]] == ref_id[r[:-1]])
               & (oth_id[p[1:]] == oth_id[p[:-1]])
               & (r[1:] - r[:-1] <= 300))
    first = np.concatenate(([0], np.flatnonzero(~chained) + 1))
    last = np.concatenate((first[1:] - 1, [len(r) - 1]))
    lo = r[first]
    hi = r[last] + K - 1  # inclusive

    # number of chain intervals over each position, and (where it is 1) which one
    cover = np.zeros(L + 1, dtype=np.int64)
    label = np.zeros(L + 1, dtype=np.int64)
    chain_no = np.arange(len(first), dtype=np.int64)
    np.add.at(cover, lo, 1)
    np.add.at(cover, hi + 1, -1)
    np.add.at(label, lo, chain_no)
    np.add.at(label, hi + 1, -chain_no)
    cover = np.cumsum(cover[:L])
    label = np.cumsum(label[:L])

    pos = np.flatnonzero(cover == 1)
    chain_first = first[label[pos]]
    is_same = same[chain_first]
    k = key[chain_first]
    partner = np.where(is_same, pos + k, k - pos)
    letter = oth[partner]
    flip = (~is_same) & (letter < 4)
    letter = np.where(flip, 3 - letter.astype(np.int16), letter).astype(np.uint8)
    calls = uncalled.copy()
    calls[pos] = letter
    calls[ref >= 4] = BAD

    # filter: all counts are taken before anything is removed
    differs = (calls < 4) & (calls != ref)
    ndiff = np.concatenate(([0], np.cumsum(differs, dtype=np.int64)))
    idx = np.flatnonzero(chained)
    a = r[idx] + K          # r1 + 21
    b = r[idx + 1]          # one past r2 - 1
    length = b - a
    keep = length >= 10
    a, b, length = a[keep], b[keep], length[keep]
    bad = 10 * (ndiff[b] - ndiff[a]) > 3 * length  # more than 0.30 x length
    for s, e in zip(a[bad], b[bad]):
        calls[s:e] = BAD
    return calls


# --------------------------------------------------------------------------
# Part B: genes
# --------------------------------------------------------------------------

# standard genetic code, written in the usual TCAG order
_AA_TCAG = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"


def amino_acid(c1, c2, c3):
    """c1..c3 are codes in A=0, C=1, G=2, T=3."""
    tcag = {3: 0, 1: 1, 0: 2, 2: 3}
    return _AA_TCAG[16 * tcag[c1] + 4 * tcag[c2] + tcag[c3]]


def annotate(ref, offsets, genes_per_contig):
    """genes_per_contig: per contig a list of (begin, end, strand, partial_begin, partial_end).

    Returns covered (int), coding (bool), strand (int8, set where coding), syn (bool [4, L])."""
    L = len(ref)
    covered = np.zeros(L, dtype=np.int32)
    for off, genes in zip(offsets, genes_per_contig):
        for begin, end, _, _, _ in genes:
            covered[off + begin - 1:off + end] += 1
    coding = np.zeros(L, dtype=bool)
    strand = np.zeros(L, dtype=np.int8)
    syn = np.zeros((4, L), dtype=bool)

    table = {}  # (c1, c2, c3) -> (aa, [(codon position, gene letter) that keep aa])
    for c1 in range(4):
        for c2 in range(4):
            for c3 in range(4):
                codon = (c1, c2, c3)
                aa = amino_acid(*codon)
                good = []
                for j in range(3):
                    for g in range(4):
                        new = list(codon)
                        new[j] = g
                        if amino_acid(*new) == aa:
                            good.append((j, g))
                table[codon] = (aa, good)

    ref_list = ref.tolist()
    cov_list = covered.tolist()
    for off, genes in zip(offsets, genes_per_contig):
        for begin, end, s, pb, pe in genes:
            length = end - begin + 1
            if pb or pe or length % 3 != 0:
                continue
            ncodon = length // 3
            for c in range(1, ncodon - 1):  # not the first, not the last
                if s == 1:
                    positions = [off + begin - 1 + 3 * c + j for j in range(3)]
                else:
                    positions = [off + end - 1 - 3 * c - j for j in range(3)]
                letters = [ref_list[q] for q in positions]
                if max(letters) >= 4 or any(cov_list[q] != 1 for q in positions):
                    continue
                if s != 1:
                    letters = [3 - x for x in letters]
                aa, good = table[tuple(letters)]
                if aa == "*":
                    continue
                for q in positions:
                    coding[q] = True
                    strand[q] = s
                for j, g in good:
                    b = g if s == 1 else 3 - g  # genome-strand letter
                    syn[b, positions[j]] = True
    return covered, coding, strand, syn


def predict_genes(seqs):
    import pyrodigal

    def as_bytes(codes):
        return np.frombuffer(b"ACGTN", dtype=np.uint8)[codes].tobytes()

    finder = pyrodigal.GeneFinder()
    training = [as_bytes(s) for s in seqs if len(s) >= 20000]
    if not training:
        training = [as_bytes(s) for s in seqs]
    finder.train(*training)
    result = []
    for s in seqs:
        result.append([(g.begin, g.end, g.strand, g.partial_begin, g.partial_end)
                       for g in finder.find_genes(as_bytes(s))])
    return result


# --------------------------------------------------------------------------
# Part B: pattern, scores, fits
# --------------------------------------------------------------------------

def pattern_tables(ref, pattern, offsets, lengths, p2):
    """Return wave2 and wave1 coefficients: arrays [4, 4, 2] (cos, sin)."""
    c = np.zeros((4, 4, 181), dtype=np.int64)
    for off, n in zip(offsets, lengths):
        if n < 360:
            continue
        codes = ref[off:off + n]
        pat = pattern[off:off + n]
        m = [pat & (codes == a) for a in range(4)]
        for a in range(4):
            for y in range(4):
                for d in range(1, 181):
                    c[a, y, d] += np.count_nonzero(m[a][:n - d] & m[y][d:])
    R = np.zeros((4, 4, 181))
    cd = c[:, :, 1:].astype(float)
    T = cd.sum(axis=(0, 1))
    row = cd.sum(axis=1)  # [a, d]
    col = cd.sum(axis=0)  # [y, d]
    R[:, :, 1:] = np.log(cd * T / (row[:, None, :] * col[None, :, :]))

    w2 = 2 * np.pi / p2
    w1 = 4 * np.pi / p2
    d = np.arange(25, 151)
    design = np.column_stack((np.cos(w2 * d), np.sin(w2 * d), np.cos(w1 * d), np.sin(w1 * d)))
    wave2 = np.zeros((4, 4, 2))
    wave1 = np.zeros((4, 4, 2))
    for a in range(4):
        for y in range(4):
            x = detrend(smooth(R[a, y]), 25, 150)
            coef = np.linalg.lstsq(design, x, rcond=None)[0]
            wave2[a, y] = coef[0:2] / ((1 + 2 * math.cos(w2)) / 3)
            wave1[a, y] = coef[2:4] / ((1 + 2 * math.cos(w1)) / 3)
    return wave2, wave1


def wave(coef, w, t):
    return coef[0] * np.cos(w * t) + coef[1] * np.sin(w * t)


def scores(ref, pattern, offsets, lengths, p2, wave2, wave1):
    """score[a, i] and control[a, i] over the joined reference."""
    w2 = 2 * np.pi / p2
    w1 = 4 * np.pi / p2
    d = np.arange(7, 151)
    L = len(ref)
    score = np.zeros((4, L))
    control = np.zeros((4, L))
    for a in range(4):
        for y in range(4):
            # weights per distance; "right" means the pattern position is at i + d
            right = wave(wave2[a, y], w2, d) + wave(wave1[a, y], w1, d)
            left = wave(wave2[y, a], w2, d) + wave(wave1[y, a], w1, d)
            cright = wave(wave2[a, y], w2, d - p2 / 4) + wave(wave1[a, y], w1, d - p2 / 8)
            cleft = wave(wave2[y, a], w2, d + p2 / 4) + wave(wave1[y, a], w1, d + p2 / 8)
            for off, n in zip(offsets, lengths):
                m = (pattern[off:off + n] & (ref[off:off + n] == y)).astype(float)
                sc = score[a, off:off + n]
                co = control[a, off:off + n]
                for k, dist in enumerate(d):
                    if dist >= n:
                        break
                    sc[:n - dist] += right[k] * m[dist:]
                    co[:n - dist] += cright[k] * m[dist:]
                    sc[dist:] += left[k] * m[:n - dist]
                    co[dist:] += cleft[k] * m[:n - dist]
    return score, control


def logistic_coef(types, x, y):
    """ML fit of logit P(y=1) = intercept[type] + coef * x. Returns coef."""
    if len(y) == 0:
        return float("nan")
    present, idx = np.unique(types, return_inverse=True)
    nt = len(present)
    y = y.astype(float)

    def loglik(beta):
        eta = beta[:nt][idx] + beta[nt] * x
        return np.sum(y * eta - np.logaddexp(0.0, eta))

    beta = np.zeros(nt + 1)
    ll = loglik(beta)
    for _ in range(100):
        eta = beta[:nt][idx] + beta[nt] * x
        mu = 0.5 * (1 + np.tanh(eta / 2))
        res = y - mu
        w = mu * (1 - mu)
        grad = np.zeros(nt + 1)
        grad[:nt] = np.bincount(idx, weights=res, minlength=nt)
        grad[nt] = np.dot(res, x)
        H = np.zeros((nt + 1, nt + 1))
        H[np.arange(nt), np.arange(nt)] = np.bincount(idx, weights=w, minlength=nt)
        H[nt, :nt] = H[:nt, nt] = np.bincount(idx, weights=w * x, minlength=nt)
        H[nt, nt] = np.dot(w * x, x)
        step = np.linalg.lstsq(H, grad, rcond=None)[0]
        t = 1.0
        while True:
            new = beta + t * step
            new_ll = loglik(new)
            if new_ll >= ll - 1e-12 * abs(ll) or t < 1e-6:
                break
            t /= 2
        moved = np.max(np.abs(new - beta))
        beta, ll = new, new_ll
        if moved < 1e-9:
            return beta[nt]
    print("warning: logistic fit did not converge")
    return beta[nt]


def site_tables(calls):
    G = calls.shape[0]
    cnt = np.stack([np.count_nonzero(calls == b, axis=0) for b in range(4)])
    ncalled = cnt.sum(axis=0)
    nall = np.count_nonzero(cnt, axis=0)
    refvalid = calls[0] < 4
    usable = refvalid & (ncalled >= math.ceil(0.5 * G))
    pattern = refvalid & (nall == 1)
    mono = usable & (nall == 1)
    # two largest counts (the other two are zero when nall == 2)
    ordered = np.sort(cnt, axis=0)
    snp = usable & (nall == 2) & (ordered[2] >= 2) & (ordered[3] > ordered[2])
    return cnt, pattern, mono, snp


def make_rows(site_class, ref, cnt, mono, snp, covered, coding, strand, syn, score, control):
    """Return (snp_rows, calibration_rows), dicts of equal-length arrays."""
    L = len(ref)
    # position i is dropped when i-1 or i+1 exists and holds an invalid reference letter
    bad_neighbour = np.zeros(L, dtype=bool)
    bad_neighbour[1:] |= ref[:-1] >= 4
    bad_neighbour[:-1] |= ref[1:] >= 4
    if site_class == "intergenic":
        in_class = covered == 0
    else:
        in_class = coding

    def finish(pos, first, second):
        keep = ~bad_neighbour[pos]
        pos, first, second = pos[keep], first[keep], second[keep]
        s = strand[pos] if site_class == "silent" else np.ones(len(pos), dtype=np.int8)
        F = np.where(s == 1, first, 3 - first)
        S = np.where(s == 1, second, 3 - second)
        u = np.minimum(F, S)
        v = np.maximum(F, S)
        gu = np.where(s == 1, u, 3 - u)
        gv = np.where(s == 1, v, 3 - v)
        return {
            "pos": pos, "first": first, "second": second,
            "y": (F < S).astype(np.int8),
            "type": 4 * u + v,
            "x": score[gu, pos] - score[gv, pos],
            "xc": control[gu, pos] - control[gv, pos],
        }

    # SNP rows
    pos = np.flatnonzero(snp & in_class)
    c = cnt[:, pos]
    major = np.argmax(c, axis=0).astype(np.int64)
    masked = np.where(c > 0, c, np.iinfo(np.int64).max)
    minor = np.argmin(masked, axis=0).astype(np.int64)
    if site_class == "silent":
        alt = np.where(major == ref[pos], minor, major)
        keep = syn[alt, pos]
        pos, major, minor = pos[keep], major[keep], minor[keep]
    snp_rows = finish(pos, major, minor)

    # calibration rows
    parts_pos, parts_first, parts_second = [], [], []
    base = np.flatnonzero(mono & in_class)
    for b in range(4):
        sel = base[ref[base] != b]
        if site_class == "silent":
            sel = sel[syn[b, sel]]
        parts_pos.append(sel)
        parts_first.append(ref[sel].astype(np.int64))
        parts_second.append(np.full(len(sel), b, dtype=np.int64))
    cal_rows = finish(np.concatenate(parts_pos), np.concatenate(parts_first),
                      np.concatenate(parts_second))
    return snp_rows, cal_rows


def fit_class(snp_rows, cal_rows):
    c = logistic_coef(cal_rows["type"], cal_rows["x"], cal_rows["y"])
    b = logistic_coef(snp_rows["type"], snp_rows["x"], snp_rows["y"])
    bc = logistic_coef(snp_rows["type"], snp_rows["xc"], snp_rows["y"])
    nz = snp_rows["x"] != 0
    if np.any(nz):
        pct = 100.0 * np.mean((snp_rows["x"][nz] > 0) == (snp_rows["y"][nz] == 1))
    else:
        pct = float("nan")
    return pct, c, b / c, bc / c


def make_logger():
    t0 = time.time()

    def log(msg):
        print("[%6.1f s] %s" % (time.time() - t0, msg), flush=True)

    return log


def load_reference(sets_path, data_dir, species):
    """Rows of the species, reference accession, reference contigs and joined coordinate."""
    rows = [r for r in read_tsv(sets_path) if r["species"] == species]
    refs = [r for r in rows if r["is_reference"] == "1"]
    if len(refs) != 1:
        raise RuntimeError("expected exactly one reference, got %d" % len(refs))
    ref_acc = refs[0]["accession"]
    ref_path = find_genome(data_dir, ref_acc)
    if ref_path is None:
        raise RuntimeError("reference genome is missing: " + ref_acc)
    ref_seqs = [c for _, c in read_fasta(ref_path)]
    ref, ref_id, offsets = join(ref_seqs)
    return rows, ref_acc, ref_seqs, ref, ref_id, offsets


def build_calls(rows, data_dir, ref_acc, ref, ref_id, log):
    """Return (accessions, CALLS table)."""
    ref_words = unique_words(ref)
    accs = [ref_acc]
    table = [ref.copy()]
    for r in rows:
        if r["is_reference"] == "1":
            continue
        acc = r["accession"]
        path = find_genome(data_dir, acc)
        if path is None:
            print("skipped (missing)", acc)
            continue
        oth, oth_id, _ = join([c for _, c in read_fasta(path)])
        calls = line_up(ref, ref_id, ref_words, oth, oth_id)
        accs.append(acc)
        table.append(calls)
        log("lined up %s: %d called, %d differ" % (
            acc, np.count_nonzero(calls < 4), np.count_nonzero((calls < 4) & (calls != ref))))
    return accs, np.stack(table).astype(np.uint8)


def save_calls(prefix, accs, calls):
    os.makedirs(os.path.dirname(os.path.abspath(prefix)), exist_ok=True)
    np.save(prefix + ".calls.npy", calls)
    with open(prefix + ".accessions.txt", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("".join(a + "\n" for a in accs))


def cmd_species(sets_path, data_dir, species, prefix):
    log = make_logger()
    rows, ref_acc, ref_seqs, ref, ref_id, offsets = load_reference(sets_path, data_dir, species)
    lengths = [len(s) for s in ref_seqs]
    log("reference %s, %d contigs, joined length %d" % (ref_acc, len(ref_seqs), len(ref)))
    accs, calls = build_calls(rows, data_dir, ref_acc, ref, ref_id, log)
    save_calls(prefix, accs, calls)

    cnt, pattern, mono, snp = site_tables(calls)
    log("pattern positions %d, monomorphic %d, SNPs %d" % (pattern.sum(), mono.sum(), snp.sum()))
    covered, coding, strand, syn = annotate(ref, offsets, predict_genes(ref_seqs))
    log("genes done: coding positions %d" % coding.sum())
    p2 = part_a_stats(ref_seqs)["p2"]
    log("p2 = %.2f" % p2)
    wave2, wave1 = pattern_tables(ref, pattern, offsets, lengths, p2)
    log("pattern tables done")
    score, control = scores(ref, pattern, offsets, lengths, p2, wave2, wave1)
    log("scores done")

    with open(prefix + ".summary.tsv", "w", encoding="utf-8", newline="\n") as summary, \
            open(prefix + ".snps.tsv", "w", encoding="utf-8", newline="\n") as snps:
        summary.write("species\tsite_class\tgenomes\tp2\tsnps\tcalibration_rows\t"
                      "pct_better\tcalib\tslope\tcontrol_slope\n")
        snps.write("site_class\tposition\tmajor\tminor\tcount_major\tcount_minor\ty\tx\txc\n")
        for site_class in ("silent", "intergenic"):
            s, c = make_rows(site_class, ref, cnt, mono, snp, covered, coding, strand, syn,
                             score, control)
            pct, calib, slope, cslope = fit_class(s, c)
            summary.write("%s\t%s\t%d\t%.2f\t%d\t%d\t%.2f\t%.5g\t%.4f\t%.4f\n" % (
                species, site_class, len(accs), p2, len(s["pos"]), len(c["pos"]),
                pct, calib, slope, cslope))
            for i in range(len(s["pos"])):
                q, ma, mi = int(s["pos"][i]), int(s["first"][i]), int(s["second"][i])
                snps.write("%s\t%d\t%s\t%s\t%d\t%d\t%d\t%.6g\t%.6g\n" % (
                    site_class, q, LETTERS[ma], LETTERS[mi], cnt[ma, q], cnt[mi, q],
                    s["y"][i], s["x"][i], s["xc"][i]))
            log("fitted " + site_class)


# --------------------------------------------------------------------------
# Part C: adjusted and frequency-weighted fits
# --------------------------------------------------------------------------

def gene_gc3(ref, offsets, genes_per_contig):
    """Per position: share of G or C among the valid third letters of the complete gene
    holding it. Set only where exactly one gene covers the position (true for all coding
    positions), NaN elsewhere."""
    covered = np.zeros(len(ref), dtype=np.int32)
    for off, genes in zip(offsets, genes_per_contig):
        for begin, end, _, _, _ in genes:
            covered[off + begin - 1:off + end] += 1
    gc3 = np.full(len(ref), np.nan)
    for off, genes in zip(offsets, genes_per_contig):
        for begin, end, s, pb, pe in genes:
            length = end - begin + 1
            if pb or pe or length % 3 != 0:
                continue
            codes = ref[off + begin - 1:off + end]
            if s != 1:
                codes = revcomp(codes)
            third = codes[2::3]
            third = third[third < 4]
            if len(third) == 0:
                continue
            own = covered[off + begin - 1:off + end] == 1
            gc3[off + begin - 1:off + end][own] = np.count_nonzero(
                (third == 1) | (third == 2)) / len(third)
    return gc3


def flank_letters(ref, pos, s):
    """n5, n3 in row orientation. A missing neighbour (no position -1) gets code BAD."""
    left = np.where(pos > 0, ref[np.maximum(pos - 1, 0)], BAD).astype(np.int64)
    right = np.where(pos < len(ref) - 1,
                     ref[np.minimum(pos + 1, len(ref) - 1)], BAD).astype(np.int64)

    def comp(a):
        return np.where(a < 4, 3 - a, BAD)

    return np.where(s == 1, left, comp(right)), np.where(s == 1, right, comp(left))


def adjusted_coef(types, y, z, n5=None, n3=None, gc3=None, chunk=100000):
    """ML fit of logit P(y=1) = nuisance terms + coef * z. Returns coef.

    With n5 None the nuisance terms are one intercept per type (the model of B8).
    Otherwise each type has its own additive n5 and n3 effects and, if gc3 is given,
    its own slope on gc3 minus the mean."""
    N = len(y)
    if N == 0:
        return float("nan")
    y = np.asarray(y, dtype=float)
    z = np.asarray(z, dtype=float)
    gc = None
    if gc3 is not None:
        if not np.all(np.isfinite(gc3)):
            raise RuntimeError("gc3 is missing for some rows")
        gc = gc3 - np.mean(gc3)

    # columns: (rows where non-zero, kind of value); first present level is the baseline
    columns = []
    for t in np.unique(types):
        in_type = types == t
        columns.append((np.flatnonzero(in_type), "one"))
        for letters in (n5, n3):
            if letters is None:
                continue
            for level in np.unique(letters[in_type])[1:]:
                columns.append((np.flatnonzero(in_type & (letters == level)), "one"))
        if gc is not None and np.ptp(gc[in_type]) > 0:
            columns.append((np.flatnonzero(in_type), "gc3"))
    p = len(columns) + 1

    def design(lo, hi):
        X = np.zeros((hi - lo, p))
        for j, (rows, kind) in enumerate(columns):
            a, b = np.searchsorted(rows, (lo, hi))
            sel = rows[a:b]
            X[sel - lo, j] = 1.0 if kind == "one" else gc[sel]
        X[:, p - 1] = z[lo:hi]
        return X

    def evaluate(beta):
        ll = 0.0
        grad = np.zeros(p)
        H = np.zeros((p, p))
        for lo in range(0, N, chunk):
            hi = min(lo + chunk, N)
            X = design(lo, hi)
            eta = X @ beta
            mu = 0.5 * (1 + np.tanh(eta / 2))
            yy = y[lo:hi]
            ll += np.sum(yy * eta - np.logaddexp(0.0, eta))
            grad += X.T @ (yy - mu)
            H += (X * (mu * (1 - mu))[:, None]).T @ X
        return ll, grad, H

    beta = np.zeros(p)
    ll, grad, H = evaluate(beta)
    for _ in range(100):
        # solve on a unit-diagonal scale
        scale = np.sqrt(np.diag(H))
        scale[scale == 0] = 1.0
        step = np.linalg.lstsq(H / np.outer(scale, scale), grad / scale, rcond=1e-12)[0] / scale
        t = 1.0
        while True:
            new = beta + t * step
            new_ll, new_grad, new_H = evaluate(new)
            if new_ll >= ll - 1e-12 * abs(ll) or t < 1e-6:
                break
            t /= 2
        moved = abs(new[-1] - beta[-1])
        beta, ll, grad, H = new, new_ll, new_grad, new_H
        gnorm = np.linalg.norm(grad)
        if gnorm < 1e-6 and moved < 1e-8 * max(1.0, abs(beta[-1])):
            big = np.max(np.abs(beta[:-1])) if p > 1 else 0.0
            if big > 15:
                print("note: a nuisance term is very large (%.1f): a cell has one outcome only" % big)
            return beta[-1]
    raise RuntimeError("adjusted fit did not converge, gradient norm %g" % np.linalg.norm(grad))


def extra_class(site_class, rows_snp, rows_cal, ref, cnt, strand, gc3_pos):
    """The Part C numbers for one site class, as a dict."""
    def attributes(rows):
        pos = rows["pos"]
        s = strand[pos] if site_class == "silent" else np.ones(len(pos), dtype=np.int8)
        n5, n3 = flank_letters(ref, pos, s)
        nmissing = np.count_nonzero((n5 >= 4) | (n3 >= 4))
        if nmissing:
            print("note: %d %s rows have no reference letter on one side" % (nmissing, site_class))
        return {"n5": n5, "n3": n3, "gc3": gc3_pos[pos] if site_class == "silent" else None}

    a_snp, a_cal = attributes(rows_snp), attributes(rows_cal)
    major = cnt[rows_snp["first"], rows_snp["pos"]]
    minor = cnt[rows_snp["second"], rows_snp["pos"]]
    w = (major - minor) / (major + minor)

    def adj(rows, attr, z):
        return adjusted_coef(rows["type"], rows["y"], z, **attr)

    c_plain = adjusted_coef(rows_cal["type"], rows_cal["y"], rows_cal["x"])
    c_adj = adj(rows_cal, a_cal, rows_cal["x"])
    x, xc = rows_snp["x"], rows_snp["xc"]
    return {
        "snps": len(w),
        "c_plain": c_plain,
        "calib_adj": c_adj,
        "slope_adj": adj(rows_snp, a_snp, x) / c_adj,
        "control_adj": adj(rows_snp, a_snp, xc) / c_adj,
        "slope_w_plain": adjusted_coef(rows_snp["type"], rows_snp["y"], w * x) / c_plain,
        "slope_w_adj": adj(rows_snp, a_snp, w * x) / c_adj,
        "control_w_adj": adj(rows_snp, a_snp, w * xc) / c_adj,
        "ceiling": float(np.mean(w)) if len(w) else float("nan"),
    }


EXTRA_COLS = ["slope_adj", "control_adj", "slope_w_plain", "slope_w_adj", "control_w_adj",
              "ceiling"]


def cmd_extra(sets_path, data_dir, species, prefix):
    log = make_logger()
    rows, ref_acc, ref_seqs, ref, ref_id, offsets = load_reference(sets_path, data_dir, species)
    lengths = [len(s) for s in ref_seqs]
    log("reference %s, %d contigs, joined length %d" % (ref_acc, len(ref_seqs), len(ref)))

    calls_path = prefix + ".calls.npy"
    if os.path.exists(calls_path):
        calls = np.load(calls_path, allow_pickle=False)
        if calls.ndim != 2 or calls.shape[1] != len(ref) or not np.array_equal(calls[0], ref):
            raise RuntimeError("saved calls do not match this reference: " + calls_path)
        log("reusing saved calls, %d genomes" % calls.shape[0])
    else:
        accs, calls = build_calls(rows, data_dir, ref_acc, ref, ref_id, log)
        save_calls(prefix, accs, calls)

    cnt, pattern, mono, snp = site_tables(calls)
    genes = predict_genes(ref_seqs)
    covered, coding, strand, syn = annotate(ref, offsets, genes)
    gc3_pos = gene_gc3(ref, offsets, genes)
    log("genes done")
    p2 = part_a_stats(ref_seqs)["p2"]
    wave2, wave1 = pattern_tables(ref, pattern, offsets, lengths, p2)
    score, control = scores(ref, pattern, offsets, lengths, p2, wave2, wave1)
    log("p2 = %.2f, scores done" % p2)

    with open(prefix + ".extra.tsv", "w", encoding="utf-8", newline="\n") as out:
        out.write("species\tsite_class\tsnps\tcalib_adj\t" + "\t".join(EXTRA_COLS) + "\n")
        for site_class in ("silent", "intergenic"):
            s, c = make_rows(site_class, ref, cnt, mono, snp, covered, coding, strand, syn,
                             score, control)
            res = extra_class(site_class, s, c, ref, cnt, strand, gc3_pos)
            out.write("%s\t%s\t%d\t%.5g\t%s\n" % (
                species, site_class, res["snps"], res["calib_adj"],
                "\t".join("%.4f" % res[k] for k in EXTRA_COLS)))
            log("fitted %s (calibration rows %d, plain calib %.5g)" % (
                site_class, len(c["pos"]), res["c_plain"]))


# --------------------------------------------------------------------------
# Part C: pooling
# --------------------------------------------------------------------------

def pool_random_effects(slopes, ses):
    """Return (pooled, lo, hi)."""
    slopes = np.asarray(slopes, dtype=float)
    ses = np.asarray(ses, dtype=float)
    k = len(slopes)
    w = 1 / ses ** 2
    fixed = np.sum(w * slopes) / np.sum(w)
    Q = np.sum(w * (slopes - fixed) ** 2)
    tau2 = max(0.0, (Q - (k - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w)))
    v = 1 / (ses ** 2 + tau2)
    pooled = np.sum(v * slopes) / np.sum(v)
    se = 1 / math.sqrt(np.sum(v))
    return pooled, pooled - 1.96 * se, pooled + 1.96 * se


def cmd_pool(slopes_path, out_path):
    want = {"role": "periodic", "variant": "main", "site_class": "silent", "snp_subset": "all",
            "model": "adjusted"}
    rows = [r for r in read_tsv(slopes_path) if all(r[k] == v for k, v in want.items())]
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    lines = ["scale\tcomponent\tspecies\tpooled\tlo\thi\n"]
    for scale in ("major_allele", "frequency_weighted"):
        for component in ("whole", "control_whole", "one_turn", "control_one_turn"):
            sel = [r for r in rows if r["scale"] == scale and r["component"] == component]
            names = [r["species"] for r in sel]
            if len(set(names)) != len(names):
                raise RuntimeError("species listed twice: %s %s" % (scale, component))
            if len(sel) < 2:
                raise RuntimeError("fewer than 2 species: %s %s" % (scale, component))
            slopes = [float(r["slope"]) for r in sel]
            ses = [float(r["se"]) for r in sel]
            if not (np.all(np.isfinite(slopes)) and np.all(np.isfinite(ses)) and min(ses) > 0):
                raise RuntimeError("unusable slope or se: %s %s" % (scale, component))
            lines.append("%s\t%s\t%d\t%.4f\t%.4f\t%.4f\n" % (
                (scale, component, len(sel)) + pool_random_effects(slopes, ses)))
            if len(sel) != 17:
                print("note: %d species (17 expected) for %s %s" % (len(sel), scale, component))
    with open(out_path, "w", encoding="utf-8", newline="\n") as out:
        out.write("".join(lines))
    print("".join(lines), end="")


# --------------------------------------------------------------------------
# Part D: outgroup tests
# --------------------------------------------------------------------------

def codon_starts(offsets, genes_per_contig, coding):
    """Lowest position of the kept codon holding each coding position, -1 elsewhere.

    Kept codons are covered by one gene only, so three coding positions that form a codon
    of a complete gene are a kept codon of that gene."""
    start = np.full(len(coding), -1, dtype=np.int64)
    for off, genes in zip(offsets, genes_per_contig):
        for begin, end, s, pb, pe in genes:
            length = end - begin + 1
            if pb or pe or length % 3 != 0:
                continue
            for c in range(1, length // 3 - 1):
                # codons are counted from the gene's own start
                lo = off + begin - 1 + 3 * c if s == 1 else off + end - 3 - 3 * c
                if coding[lo] and coding[lo + 1] and coding[lo + 2]:
                    start[lo:lo + 3] = lo
    return start


def outgroup_valid(ref, out, pos, start):
    """Is the outgroup letter at each (coding) position of pos valid (D2)?"""
    ok = out[pos] < 4
    for j in range(3):
        q = start[pos] + j
        ok &= (q == pos) | ((out[q] < 4) & (out[q] == ref[q]))
    return ok


def hyper_weights(k, n):
    """H(j), j = 1..9."""
    total = math.comb(n, 10)
    return [math.comb(k, j) * math.comb(n - k, 10 - j) / total for j in range(1, 10)]


def hyper_table(k, n):
    """[SNPs, 9] table of H(j)."""
    seen = {}
    H = np.zeros((len(k), 9))
    for i, key in enumerate(zip(k.tolist(), n.tolist())):
        if key not in seen:
            seen[key] = hyper_weights(*key)
        H[i] = seen[key]
    return H


def frequency_test(d, H):
    """D4. d and H are those of the polarised SNPs with n >= 10."""
    nz = d != 0
    d, H = d[nz], H[nz]
    if len(d) == 0:
        return {"n_improving": 0, "n_worsening": 0, "mean_improving": float("nan"),
                "mean_worsening": float("nan"), "freq_diff": float("nan")}
    m = np.median(np.abs(d))
    keep = np.abs(d) >= m
    j = np.arange(1, 10)

    def mean_of(group):
        den = H[group].sum()
        return float((H[group] * (j / 10)).sum() / den) if den > 0 else float("nan")

    up, down = keep & (d > 0), keep & (d < 0)
    a, b = mean_of(up), mean_of(down)
    return {"n_improving": int(up.sum()), "n_worsening": int(down.sum()),
            "mean_improving": a, "mean_worsening": b, "freq_diff": a - b}


def mk_test(d, f):
    """D5."""
    fi, fw = int(np.sum(f > 0)), int(np.sum(f < 0))
    si, sw = int(np.sum(d > 0)), int(np.sum(d < 0))
    value = math.log((fi / fw) / (si / sw)) if min(fi, fw, si, sw) > 0 else float("nan")
    return {"fixed_improving": fi, "fixed_worsening": fw, "snp_improving": si,
            "snp_worsening": sw, "ln_mk": value}


def error_shares(mono_ref, mono_out, mono_s, anc, der, snp_s):
    """eps per SNP. mono_*: reference letter, outgroup letter and strand of the monomorphic
    fourfold sites where both outgroups agree; anc, der, snp_s: the SNPs."""
    def orient(a, s):
        return np.where(s == 1, a, 3 - a)

    M = np.zeros((4, 4))
    np.add.at(M, (orient(mono_ref, mono_s), orient(mono_out, mono_s)), 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        e = M / M.sum(axis=1, keepdims=True)
        a, dd = orient(anc, snp_s), orient(der, snp_s)
        return e[dd, a] / (e[dd, a] + e[a, a])


def quantile_weights(d):
    """rho per SNP (D6); d holds the non-zero values of the SNPs used."""
    size = np.abs(d)
    edges = np.quantile(size, np.arange(1, 10) / 10)
    bins = np.searchsorted(edges, size, side="right")  # number of edges <= |d|
    P = 1 + np.bincount(bins[d > 0], minlength=10)
    Q = 1 + np.bincount(bins[d < 0], minlength=10)
    return np.where(d > 0, Q[bins] / P[bins], P[bins] / Q[bins])


def tilt_table(g):
    """tilt(j, g) = j * B(j, g) for j = 1..9: array [len(g), 9]."""
    from scipy.special import hyp1f1
    g = np.asarray(g, dtype=float)
    out = np.ones((len(g), 9))
    small = np.abs(g) < 1
    big_pos = (g >= 1)
    big_neg = (g <= -1)
    zero = g == 0
    for j in range(1, 10):
        one_minus = np.zeros(len(g))  # 1 - exp(-g) M(j, 10, g) = 1 - M(10 - j, 10, -g)
        # near 0 sum the series of M(10 - j, 10, -g) without its leading 1 (no cancellation)
        z = -g[small]
        term = np.ones(len(z))
        total = np.zeros(len(z))
        for n in range(1, 25):
            term = term * ((10 - j + n - 1) / (10 + n - 1)) * z / n
            total += term
        one_minus[small] = -total
        one_minus[big_pos] = 1 - np.exp(-g[big_pos]) * hyp1f1(j, 10, g[big_pos])
        one_minus[big_neg] = 1 - hyp1f1(10 - j, 10, -g[big_neg])
        with np.errstate(invalid="ignore", divide="ignore"):
            value = 10 / (10 - j) * one_minus / (-np.expm1(-g))
        value[zero] = 1.0
        out[:, j - 1] = value
    return out


class SlopeModel:
    """Log-likelihood of D6 in theta = (s, ln r_2 .. ln r_9), with its gradient."""

    def __init__(self, d, H, eps, rho, free_r=True):
        self.d, self.H = d, H
        self.a = (1 - eps) / ((1 - eps) + eps * rho)
        self.b = 1 - self.a
        self.free_r = free_r
        self.size = 9 if free_r else 1

    def parts(self, s, lnr):
        r = np.exp(lnr - np.max(lnr))
        fwd = tilt_table(s * self.d) * r
        fwd /= fwd.sum(axis=1, keepdims=True)
        rev = tilt_table(-s * self.d) * r
        rev /= rev.sum(axis=1, keepdims=True)
        return fwd, rev

    def mix(self, fwd, rev):
        # column j - 1 of rev[:, ::-1] is the value at 10 - j
        return self.a[:, None] * fwd + self.b[:, None] * rev[:, ::-1]

    def lnr(self, theta):
        lnr = np.zeros(9)
        if self.free_r:
            lnr[1:] = theta[1:]
        return lnr

    def value(self, theta):
        m = self.mix(*self.parts(theta[0], self.lnr(theta)))
        return float(np.sum(self.H * np.log(np.where(self.H > 0, m, 1.0))))

    def gradient(self, theta):
        s, lnr = theta[0], self.lnr(theta)
        fwd, rev = self.parts(s, lnr)
        m = self.mix(fwd, rev)
        ratio = self.H / np.where(self.H > 0, m, 1.0)
        h = 1e-5
        up = self.mix(*self.parts(s + h, lnr))
        down = self.mix(*self.parts(s - h, lnr))
        grad = np.zeros(self.size)
        grad[0] = np.sum(ratio * (up - down)) / (2 * h)
        if self.free_r:
            wa = ratio * self.a[:, None] * fwd                          # indexed by j
            wb = (ratio * self.b[:, None] * rev[:, ::-1])[:, ::-1]      # indexed by 10 - j
            full = (wa.sum(axis=0) + wb.sum(axis=0)
                    - wa.sum(axis=1) @ fwd - wb.sum(axis=1) @ rev)
            grad[1:] = full[1:]
        return grad


def newton_maximise(model, theta):
    """Damped Newton; the Hessian comes from central differences of the gradient."""
    p = model.size
    value = model.value(theta)
    for _ in range(100):
        grad = model.gradient(theta)
        H = np.zeros((p, p))
        h = 1e-4
        for i in range(p):
            e = np.zeros(p)
            e[i] = h
            H[:, i] = (model.gradient(theta + e) - model.gradient(theta - e)) / (2 * h)
        H = (H + H.T) / 2
        vals, vecs = np.linalg.eigh(-H)
        vals = np.maximum(np.abs(vals), 1e-8 * max(np.abs(vals).max(), 1e-12))
        step = vecs @ ((vecs.T @ grad) / vals)
        longest = np.max(np.abs(step))
        if longest > 1:
            step /= longest
        t = 1.0
        while True:
            new = theta + t * step
            new_value = model.value(new)
            if new_value >= value - 1e-12 * abs(value) or t < 1e-8:
                break
            t /= 2
        moved = np.max(np.abs(new - theta))
        theta, value = new, new_value
        if moved < 1e-6:
            return theta, value
    raise RuntimeError("slope model did not converge")


def fit_slope(d, H, eps, rho, free_r=True, label=None):
    """Return (s, theta, value). Restarted from other points; s +- 0.01 must be worse."""
    model = SlopeModel(d, H, eps, rho, free_r)
    theta, value = newton_maximise(model, np.zeros(model.size))
    again, again_value = newton_maximise(model, theta.copy())
    other = np.zeros(model.size)
    other[0] = theta[0] + 1.0
    far, far_value = newton_maximise(model, other)
    for cand, cand_value in ((again, again_value), (far, far_value)):
        if abs(cand[0] - theta[0]) > 1e-4:
            raise RuntimeError("restarts disagree: s = %.8g and %.8g (ll %.8f, %.8f)"
                               % (theta[0], cand[0], value, cand_value))
    for delta in (-0.01, 0.01):
        moved = theta.copy()
        moved[0] += delta
        if not model.value(moved) < value:
            raise RuntimeError("moving the slope by %g does not lower the likelihood" % delta)
    if label:
        print("  %s: s = %.8g (restarts %.8g, %.8g), ll = %.6f, |gradient| = %.2g" % (
            label, theta[0], again[0], far[0], value,
            np.linalg.norm(model.gradient(theta))), flush=True)
    return theta[0], theta, value


def slope_test(d, H, eps, label):
    """D6 for the polarised SNPs with n >= 10. Returns (slope, slope_no_error, error_share)."""
    nz = d != 0
    d, H, eps = d[nz], H[nz], eps[nz]
    if len(d) == 0:
        return float("nan"), float("nan"), float("nan")
    if not np.all(np.isfinite(eps)):
        raise RuntimeError("error share is undefined for some SNPs")
    rho = quantile_weights(d)
    s = fit_slope(d, H, eps, rho, label=label)[0]
    s0 = fit_slope(d, H, np.zeros(len(d)), rho, label=label + " without error")[0]
    return s, s0, float(np.mean(eps))


OUT_WHOLE_COLS = ["n_improving", "n_worsening", "mean_improving", "mean_worsening", "freq_diff",
                  "fixed_improving", "fixed_worsening", "snp_improving", "snp_worsening",
                  "ln_mk", "slope", "slope_no_error"]


def cmd_outgroup(sets_path, data_dir, species, prefix, out1_acc, out2_acc):
    log = make_logger()
    rows, ref_acc, ref_seqs, ref, ref_id, offsets = load_reference(sets_path, data_dir, species)
    lengths = [len(s) for s in ref_seqs]
    log("reference %s, %d contigs, joined length %d" % (ref_acc, len(ref_seqs), len(ref)))

    calls_path = prefix + ".calls.npy"
    if os.path.exists(calls_path):
        calls = np.load(calls_path, allow_pickle=False)
        if calls.ndim != 2 or calls.shape[1] != len(ref) or not np.array_equal(calls[0], ref):
            raise RuntimeError("saved calls do not match this reference: " + calls_path)
        log("reusing saved calls, %d genomes" % calls.shape[0])
    else:
        accs, calls = build_calls(rows, data_dir, ref_acc, ref, ref_id, log)
        save_calls(prefix, accs, calls)

    # D1
    ref_words = unique_words(ref)
    outs = []
    for acc in (out1_acc, out2_acc):
        path = find_genome(data_dir, acc)
        if path is None:
            raise RuntimeError("outgroup genome is missing: " + acc)
        oth, oth_id, _ = join([c for _, c in read_fasta(path)])
        outs.append(line_up(ref, ref_id, ref_words, oth, oth_id))
        log("lined up outgroup %s: %d called, %d differ" % (
            acc, np.count_nonzero(outs[-1] < 4),
            np.count_nonzero((outs[-1] < 4) & (outs[-1] != ref))))
    out1, out2 = outs

    cnt, pattern, mono, _ = site_tables(calls)
    genes = predict_genes(ref_seqs)
    covered, coding, strand, syn = annotate(ref, offsets, genes)
    start = codon_starts(offsets, genes, coding)
    if not np.array_equal(start >= 0, coding):
        raise RuntimeError("codon table does not match the coding positions")
    p2 = part_a_stats(ref_seqs)["p2"]
    wave2, wave1 = pattern_tables(ref, pattern, offsets, lengths, p2)
    score, control = scores(ref, pattern, offsets, lengths, p2, wave2, wave1)
    log("p2 = %.2f, scores done" % p2)

    # D2
    fourfold = coding & syn.all(axis=0)
    ncalled = cnt.sum(axis=0)
    usable = (calls[0] < 4) & (ncalled >= math.ceil(0.5 * calls.shape[0]))
    two = usable & (np.count_nonzero(cnt, axis=0) == 2) & (np.sort(cnt, axis=0)[2] >= 2)
    snp_pos = np.flatnonzero(two & fourfold)
    snps_in_class = len(snp_pos)

    def valid_pair(pos):
        return outgroup_valid(ref, out1, pos, start) & outgroup_valid(ref, out2, pos, start)

    o = out1[snp_pos].astype(np.int64)
    ok = valid_pair(snp_pos) & (out1[snp_pos] == out2[snp_pos])
    ok[ok] = cnt[o[ok], snp_pos[ok]] > 0
    pos, anc = snp_pos[ok], o[ok]
    present = (cnt[:, pos] > 0)
    present[anc, np.arange(len(pos))] = False
    der = np.argmax(present, axis=0).astype(np.int64)
    k = cnt[der, pos]
    n = k + cnt[anc, pos]

    mono4 = np.flatnonzero(mono & fourfold)
    mono4 = mono4[valid_pair(mono4)]
    r = ref[mono4].astype(np.int64)
    a1 = out1[mono4].astype(np.int64)
    a2 = out2[mono4].astype(np.int64)
    sites_compared = len(mono4)
    branch_first = int(np.sum((a1 != r) & (a2 == r)))
    branch_second = int(np.sum((a2 != r) & (a1 == r)))
    same = a1 == a2
    fixed = same & (a1 != r)
    fix_pos, fix_r, fix_o = mono4[fixed], r[fixed], a1[fixed]

    # D3
    nothing = np.zeros(len(ref), dtype=bool)
    _, cal = make_rows("silent", ref, cnt, mono & fourfold, nothing, covered, coding, strand,
                       syn, score, control)
    c = logistic_coef(cal["type"], cal["x"], cal["y"])
    log("calib = %.6g from %d rows" % (c, len(cal["y"])))

    edge = np.concatenate(([False], ref[:-1] >= 4)) | np.concatenate((ref[1:] >= 4, [False]))
    print("note: %d polarised SNPs and %d fixed differences have an invalid neighbour (kept)" % (
        edge[pos].sum(), edge[fix_pos].sum()))

    big = n >= 10
    H = hyper_table(k[big], n[big])
    eps = error_shares(r[same], a1[same], strand[mono4[same]], anc, der, strand[pos])[big]

    result = {}
    error_share = {}
    for component, table in (("whole", score), ("control", control)):
        d = c * (table[der, pos] - table[anc, pos])
        f = c * (table[fix_r, fix_pos] - table[fix_o, fix_pos])
        res = frequency_test(d[big], H)
        res.update(mk_test(d, f))
        res["slope"], res["slope_no_error"], error_share[component] = slope_test(
            d[big], H, eps, component)
        result[component] = res
        log("done " + component)
    if error_share["whole"] != error_share["control"]:
        print("note: error share over the control SNPs differs: %.6g" % error_share["control"])

    general = [("genomes", calls.shape[0]), ("p2", float(p2)), ("calib", float(c)),
               ("snps_in_class", snps_in_class), ("snps_polarised", len(pos)),
               ("fixed_differences", len(fix_pos)), ("sites_compared", sites_compared),
               ("branch_first", branch_first), ("branch_second", branch_second),
               ("error_share", error_share["whole"])]

    def text(v):
        return "%d" % v if isinstance(v, (int, np.integer)) else "%.5g" % v

    lines = ["species\tcomponent\tquantity\tvalue\n"]
    for name, v in general:
        lines.append("%s\tall\t%s\t%s\n" % (species, name, text(v)))
    for component in ("whole", "control"):
        for name in OUT_WHOLE_COLS:
            lines.append("%s\t%s\t%s\t%s\n" % (species, component, name,
                                               text(result[component][name])))
    with open(prefix + ".outgroup.tsv", "w", encoding="utf-8", newline="\n") as out:
        out.write("".join(lines))
    log("written")


# --------------------------------------------------------------------------
# self-tests
# --------------------------------------------------------------------------

def check(cond, what):
    if not cond:
        raise AssertionError(what)
    print("ok  ", what)


def seq(text):
    return encode(text.encode())


def revcomp(codes):
    return np.where(codes < 4, 3 - codes.astype(np.int16), BAD).astype(np.uint8)[::-1]


def test_pair_counts():
    texts = ["ACGTNACGAacgtTTANNGCA", "GGGTACA"]
    valid, same = pair_counts([seq(t) for t in texts], 25)
    for d in range(26):
        v = 0
        s = [0, 0, 0, 0]
        for t in texts:
            t = t.upper()
            for i in range(len(t) - d):
                if t[i] in LETTERS and t[i + d] in LETTERS:
                    v += 1
                    if t[i] == t[i + d]:
                        s[LETTERS.index(t[i])] += 1
        assert valid[d] == v and list(same[:, d]) == s, (d, valid[d], v)
    check(True, "pair counting equals brute force, d = 0..25, two contigs with N")


def test_amplitude():
    check(np.allclose(hann(3), [0.5, 1.0, 0.5]), "Hann taper of length 3 is 0.5, 1, 0.5")
    d = np.arange(300, 1101)
    x = 3.0 * np.cos(2 * np.pi * d / 21.5 + 0.7)
    check(abs(amplitude(x, 300, 21.5) - 3.0) < 1e-3, "amplitude of a pure cosine of height 3 is 3")
    check(amplitude(x, 300, 10.0) < 1e-3, "amplitude far from the period is near 0")
    bg = background_periods(801, 21.5)
    check(all(5 <= p <= 40 and all(abs(1 / p - h / 21.5) > 3 / 801 for h in range(1, 7))
              for p in bg) and len(bg) > 20, "background periods respect the limits")


def test_line_up():
    rng = np.random.default_rng(1)
    c1 = rng.integers(0, 4, 3000).astype(np.uint8)
    c2 = rng.integers(0, 4, 2000).astype(np.uint8)
    ref, ref_id, _ = join([c1, c2])
    truth = ref.copy()

    o1 = c1.copy()
    snps = [500, 900, 915, 2400]
    for q in snps:
        o1[q] = (o1[q] + 1) % 4
        truth[q] = o1[q]
    # a block where every second letter differs (filter must blank the stretch)
    block = np.arange(1800, 1860, 2)
    o1[block] = (o1[block] + 2) % 4
    # an invalid letter in the other genome
    o1[2700] = BAD
    # 50-letter deletion at 1200..1249
    o1 = np.concatenate((o1[:1200], o1[1250:]))
    o2 = c2.copy()
    o2[700] = (o2[700] + 3) % 4
    truth[3001 + 700] = o2[700]

    # second contig reverse complemented, and contigs given in swapped order
    oth, oth_id, _ = join([revcomp(o2), o1])
    calls = line_up(ref, ref_id, unique_words(ref), oth, oth_id)

    for q in snps + [3001 + 700]:
        assert calls[q] == truth[q] and calls[q] != ref[q], q
    check(True, "planted SNPs called, including one in the reverse-complemented contig")
    check(np.all(calls[1202:1248] == BAD), "deleted stretch is uncalled")
    check(np.all(calls[1800:1859] == BAD), "stretch with >30% differences is uncalled")
    check(calls[2700] == BAD, "invalid partner letter gives uncalled")
    check(calls[3000] == BAD and calls[-1] == BAD, "contig separators are uncalled")
    clean = np.ones(len(ref), dtype=bool)
    clean[1195:1255] = False
    clean[1795:1865] = False
    clean[2700] = False
    clean[[3000, len(ref) - 1]] = False
    check(np.array_equal(calls[clean], truth[clean]), "every other position is called correctly")

    one = line_up(ref, ref_id, unique_words(ref), *join([c1[:21]])[:2])
    check(np.all(one == BAD), "with fewer than 2 anchors everything is uncalled")


def test_syn():
    # ATG GCT CTG TAA : codons GCT (Ala) and CTG (Leu) are kept
    gene = "ATGGCTCTGTAA"
    expect = {3: "G", 4: "C", 5: "ACGT", 6: "CT", 7: "T", 8: "ACGT"}
    for strand_sign in (1, -1):
        fwd = seq("CC" + gene + "GG")
        codes = fwd if strand_sign == 1 else revcomp(fwd)
        ref, _, offsets = join([codes])
        covered, coding, strand, syn = annotate(
            ref, offsets, [[(3, 14, strand_sign, False, False)]])
        for gpos in range(len(gene)):
            q = 2 + gpos if strand_sign == 1 else len(codes) - 1 - (2 + gpos)
            got = {b for b in range(4) if syn[b, q]}
            if strand_sign == -1:
                got = {3 - b for b in got}  # back to gene letters
            want = {LETTERS.index(ch) for ch in expect.get(gpos, "")}
            assert got == want, (strand_sign, gpos, got, want)
            assert coding[q] == (gpos in expect)
        check(covered.sum() == 12, "syn table on a hand-written gene, strand %+d" % strand_sign)
    # overlap removes kept codons
    ref, _, offsets = join([seq("CCATGGCTCTGTAAGG")])
    coding = annotate(ref, offsets, [[(3, 14, 1, False, False), (7, 9, 1, True, False)]])[1]
    # both middle codons (5..7 and 8..10) touch the second gene at 6..8
    check(not coding.any(), "codons touching an overlap are not kept")


def test_scores():
    rng = np.random.default_rng(2)
    seqs = [rng.integers(0, 4, n).astype(np.uint8) for n in (260, 90, 5)]
    ref, ref_id, offsets = join(seqs)
    pattern = (ref < 4) & (rng.random(len(ref)) < 0.8)
    wave2 = rng.normal(size=(4, 4, 2))
    wave1 = rng.normal(size=(4, 4, 2))
    p2 = 21.37
    score, control = scores(ref, pattern, offsets, [len(s) for s in seqs], p2, wave2, wave1)
    w2, w1 = 2 * math.pi / p2, 4 * math.pi / p2

    def f(a, y, t2, t1):
        return (wave2[a, y, 0] * math.cos(w2 * t2) + wave2[a, y, 1] * math.sin(w2 * t2)
                + wave1[a, y, 0] * math.cos(w1 * t1) + wave1[a, y, 1] * math.sin(w1 * t1))

    for i in [0, 3, 100, 259, 261, 300, 352]:
        for a in range(4):
            sc = co = 0.0
            for d in range(7, 151):
                for j, right in ((i + d, True), (i - d, False)):
                    if 0 <= j < len(ref) and ref_id[j] == ref_id[i] and pattern[j]:
                        y = ref[j]
                        if right:
                            sc += f(a, y, d, d)
                            co += f(a, y, d - p2 / 4, d - p2 / 8)
                        else:
                            sc += f(y, a, d, d)
                            co += f(y, a, d + p2 / 4, d + p2 / 8)
            assert abs(sc - score[a, i]) < 1e-9 and abs(co - control[a, i]) < 1e-9, (i, a)
    check(True, "score and control equal brute force")


def test_logistic():
    rng = np.random.default_rng(3)
    types = rng.integers(0, 3, 20000)
    x = rng.normal(size=20000)
    y = (rng.random(20000) < 1 / (1 + np.exp(-(types - 1 + 0.7 * x)))).astype(np.int8)
    from scipy.optimize import minimize

    def nll(beta):
        eta = beta[:3][types] + beta[3] * x
        return -np.sum(y * eta - np.logaddexp(0, eta))

    ref = minimize(nll, np.zeros(4), method="BFGS", options={"gtol": 1e-6}).x[3]
    check(abs(logistic_coef(types, x, y) - ref) < 1e-4, "logistic coefficient agrees with scipy")


def test_attributes():
    # gene on strand -1: genome holds the reverse complement of CC ATG GCT CTG TAA GG
    codes = revcomp(seq("CCATGGCTCTGTAAGG"))
    ref, _, offsets = join([codes])
    gc3 = gene_gc3(ref, offsets, [[(3, 14, -1, False, False)]])
    check(np.allclose(gc3[2:14], 0.5) and np.isnan(gc3[0]),
          "gc3 of ATG GCT CTG TAA on strand -1 is 2 of 4")
    # the T of GCT (index 7 of the gene-strand text) is between C (before) and C (after)
    q = len(codes) - 1 - 7
    n5, n3 = flank_letters(ref, np.array([q, q]), np.array([-1, 1]))
    check(list(n5) == [1, 2] and list(n3) == [1, 2],
          "flank letters follow the row orientation")


def test_adjusted():
    rng = np.random.default_rng(4)
    N = 60000
    types = rng.integers(0, 6, N)
    n5 = rng.integers(0, 4, N)
    n3 = rng.integers(0, 4, N)
    n5[(types == 5) & (n5 == 0)] = 1  # one level absent in one type
    gc3 = rng.random(N)
    I = rng.normal(size=6)
    A = rng.normal(size=(6, 4))
    B = rng.normal(size=(6, 4))
    D = rng.normal(size=6)
    z = rng.normal(size=N) + 0.3 * A[types, n5] + gc3  # correlated with the other terms
    eta = I[types] + A[types, n5] + B[types, n3] + D[types] * gc3 + 0.8 * z
    prob = 1 / (1 + np.exp(-eta))
    # with y equal to the true probability the likelihood peaks exactly at the truth
    got = adjusted_coef(types, prob, z, n5, n3, gc3, chunk=7000)
    check(abs(got - 0.8) < 1e-7, "adjusted fit recovers a known coefficient (exact probabilities)")
    y = (rng.random(N) < prob).astype(np.int8)
    got = adjusted_coef(types, y, z, n5, n3, gc3)
    check(abs(got - 0.8) < 0.05, "adjusted fit is near the known coefficient on 0/1 outcomes")
    check(abs(adjusted_coef(types, y, z) - logistic_coef(types, z, y)) < 1e-7,
          "without n5, n3, gc3 it equals the B8 fit")


def test_pool():
    # slopes 0 and 3 with se 1 and 2: w = 1, 1/4; fixed = 0.6; Q = 1.8; tau2 = 0.8 / 0.4 = 2;
    # v = 1/3, 1/6; pooled = 1; se = sqrt(2)
    got = pool_random_effects([0.0, 3.0], [1.0, 2.0])
    want = (1.0, 1 - 1.96 * math.sqrt(2), 1 + 1.96 * math.sqrt(2))
    check(np.allclose(got, want), "pooling equals the hand-computed example, tau2 = 2")
    # equal slopes: Q = 0, tau2 = 0, se = 1 / sqrt(2)
    got = pool_random_effects([5.0, 5.0], [1.0, 1.0])
    check(np.allclose(got, (5.0, 5 - 1.96 / math.sqrt(2), 5 + 1.96 / math.sqrt(2))),
          "pooling with tau2 cut off at 0")


def test_hyper():
    from scipy.stats import hypergeom
    for k, n in ((3, 12), (11, 14), (2, 10), (20, 31)):
        assert np.allclose(hyper_weights(k, n), hypergeom.pmf(np.arange(1, 10), n, k, 10))
    H = hyper_weights(3, 12)
    check(H[3:] == [0.0] * 6 and abs(H[0] - 3 / 66) < 1e-15, "H(j) for k = 3, n = 12")


def test_median_rule():
    H = np.zeros((6, 9))
    for i, j in enumerate((1, 2, 3, 4, 5, 6)):
        H[i, j - 1] = 1.0
    # non-zero |d| = 1, 2, 3, 4: median 2.5 keeps the last two
    got = frequency_test(np.array([1.0, -2.0, 3.0, -4.0, 0.0, 0.0]), H)
    check(got["n_improving"] == 1 and got["n_worsening"] == 1
          and abs(got["freq_diff"] - (0.3 - 0.4)) < 1e-12,
          "median rule: zeros left out, even count uses the mean of the middle two")
    got = frequency_test(np.array([1.0, -2.0, 2.0, 3.0, -0.5]), H[:5])
    check(got["n_improving"] == 2 and got["n_worsening"] == 1, "values equal to the median stay")
    d = np.concatenate((np.arange(1.0, 21.0), [-0.5]))
    rho = quantile_weights(d)
    size = np.abs(d)
    edges = np.quantile(size, [q / 10 for q in range(1, 10)])
    for i in range(len(d)):
        same = [j for j in range(len(d)) if sum(edges <= size[j]) == sum(edges <= size[i])]
        P = 1 + sum(d[j] > 0 for j in same)
        Q = 1 + sum(d[j] < 0 for j in same)
        assert abs(rho[i] - (Q / P if d[i] > 0 else P / Q)) < 1e-12
    check(True, "rho equals a direct count over the quantile bins")


def test_kummer():
    from scipy.integrate import quad
    from scipy.special import hyp1f1
    for j in range(1, 10):
        for g in (-12.0, -0.3, 0.7, 9.0):
            a = math.exp(-g) * hyp1f1(j, 10, g)
            b = hyp1f1(10 - j, 10, -g)
            assert abs(a - b) <= 1e-10 * abs(a), (j, g, a, b)
    check(True, "Kummer identity exp(-g) M(j,10,g) = M(10-j,10,-g)")
    gs = np.array([-30.0, -3.0, -1.0, -0.999, -1e-9, 0.0, 1e-9, 0.999, 1.0, 4.0, 40.0])
    T = tilt_table(gs)
    for i, g in enumerate(gs):
        for j in range(1, 10):
            if abs(g) < 1e-6:
                want = 1.0
            else:
                integral = quad(lambda x: x ** (j - 1) * (1 - x) ** (9 - j)
                                * math.expm1(-g * (1 - x)) / math.expm1(-g), 0, 1,
                                epsabs=0, epsrel=1e-12)[0]
                want = j * math.comb(10, j) * integral
            assert abs(T[i, j - 1] - want) < 1e-7 * abs(want), (g, j, T[i, j - 1], want)
    check(True, "tilt(j, g) equals numerical integration of the sample frequency spectrum")


def test_codon_rule():
    # CC ATG GCT CTG TAA GG: fourfold positions are the third letters of GCT and CTG
    for sign in (1, -1):
        fwd = seq("CCATGGCTCTGTAAGG")
        codes = fwd if sign == 1 else revcomp(fwd)
        ref, _, offsets = join([codes])
        genes = [[(3, 14, sign, False, False)]]
        _, coding, _, syn = annotate(ref, offsets, genes)
        start = codon_starts(offsets, genes, coding)
        at = (lambda i: i) if sign == 1 else (lambda i: len(codes) - 1 - i)
        four = np.flatnonzero(coding & syn.all(axis=0))
        assert sorted(four) == sorted([at(7), at(10)])
        p = at(7)  # third letter of GCT; its codon is text positions 5..7
        for change, want in ((None, True), ((7, "other"), True), ((5, "other"), False),
                             ((6, BAD), False), ((7, BAD), False), ((8, BAD), True),
                             ((4, BAD), True)):
            out = ref.copy()
            if change:
                q = at(change[0])
                out[q] = (ref[q] + 1) % 4 if change[1] == "other" else BAD
            assert outgroup_valid(ref, out, np.array([p]), start)[0] == want, (sign, change)
        check(True, "fourfold sites and the codon rule, strand %+d" % sign)


def test_error_shares():
    # strand -1 sites count as their complements: the four rows fill e[A][A] and e[A][G]
    ref = np.array([0, 0, 3, 3])
    out = np.array([0, 2, 3, 3])
    s = np.array([1, 1, -1, -1])
    # gene letters: (A,A), (A,G), (A,A), (A,A); plus (G,G) and (G,A) once each
    ref = np.concatenate((ref, [2, 2]))
    out = np.concatenate((out, [2, 0]))
    s = np.concatenate((s, [1, 1]))
    eps = error_shares(ref, out, s, np.array([0, 3]), np.array([2, 1]), np.array([1, -1]))
    # both SNPs are ancestral A, derived G in gene orientation: e[G][A] = 1/2, e[A][A] = 3/4
    check(np.allclose(eps, 0.5 / (0.5 + 0.75)), "error share in gene orientation")


def test_slope_model():
    rng = np.random.default_rng(5)
    N = 400
    d = rng.normal(size=N) * 2
    n = rng.integers(10, 30, N)
    k = 1 + rng.integers(0, n - 1)
    H = hyper_table(k, n)
    eps = rng.random(N) * 0.2
    rho = rng.random(N) * 2 + 0.2

    def direct(s, r):
        t_f, t_r = tilt_table(s * d), tilt_table(-s * d)
        total = 0.0
        for i in range(N):
            qf = [r[j] * t_f[i, j] for j in range(9)]
            qr = [r[j] * t_r[i, j] for j in range(9)]
            sf, sr = sum(qf), sum(qr)
            for j in range(1, 10):
                m = ((1 - eps[i]) * qf[j - 1] / sf + eps[i] * rho[i] * qr[10 - j - 1] / sr) \
                    / ((1 - eps[i]) + eps[i] * rho[i])
                total += H[i, j - 1] * math.log(m)
        return total

    r = np.concatenate(([1.0], rng.random(8) + 0.3))
    theta = np.concatenate(([0.4], np.log(r[1:])))
    model = SlopeModel(d, H, eps, rho)
    check(abs(model.value(theta) - direct(0.4, r)) < 1e-8,
          "likelihood equals a direct loop (reversed index 10 - j)")
    num = []
    for i in range(9):
        e = np.zeros(9)
        e[i] = 1e-5
        num.append((model.value(theta + e) - model.value(theta - e)) / 2e-5)
    check(np.allclose(model.gradient(theta), num, rtol=1e-5, atol=1e-4),
          "gradient equals numerical differences")
    # with r fixed at 1 there is one unknown: compare with a grid search
    s = fit_slope(d, H, eps, rho, free_r=False)[0]
    one = SlopeModel(d, H, eps, rho, free_r=False)
    grid = np.arange(s - 0.5, s + 0.5, 0.001)
    best = grid[int(np.argmax([one.value(np.array([g])) for g in grid]))]
    check(abs(best - s) <= 0.001, "slope agrees with a grid search")
    _, theta, value = fit_slope(d, H, eps, rho)
    worse = all(model.value(theta + delta * np.eye(9)[i]) < value
                for i in range(9) for delta in (-0.01, 0.01))
    check(worse, "full fit: moving any parameter lowers the likelihood")


def cmd_selftest():
    test_pair_counts()
    test_amplitude()
    test_line_up()
    test_syn()
    test_scores()
    test_logistic()
    test_attributes()
    test_adjusted()
    test_pool()
    test_hyper()
    test_median_rule()
    test_kummer()
    test_codon_rule()
    test_error_shares()
    test_slope_model()
    print("all self-tests passed")


def main(argv):
    if argv[:1] == ["selftest"] and len(argv) == 1:
        cmd_selftest()
    elif argv[:1] == ["scan"] and len(argv) == 4:
        cmd_scan(*argv[1:])
    elif argv[:1] == ["species"] and len(argv) == 5:
        cmd_species(*argv[1:])
    elif argv[:1] == ["extra"] and len(argv) == 5:
        cmd_extra(*argv[1:])
    elif argv[:1] == ["pool"] and len(argv) == 3:
        cmd_pool(*argv[1:])
    elif argv[:1] == ["outgroup"] and len(argv) == 7:
        cmd_outgroup(*argv[1:])
    else:
        print(__doc__)
        sys.exit(2)


if __name__ == "__main__":
    main(sys.argv[1:])
