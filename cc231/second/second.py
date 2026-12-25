"""Independent second implementation of cc231/SPEC.md.

Usage:  python -I second.py LISTING.tsv DATA_DIR OUT_DIR
        python -I second.py --selftest
"""
import glob
import gzip
import os
import random
import re
import sys
import time
from multiprocessing import Pool

import numpy as np
import pyhmmer

WORKERS = 4
CLASSES = ["intact", "cut", "remnant", "motif", "none"]

# ---------------------------------------------------------------- sequences
COMP = bytes.maketrans(b"ACGTRYSWKMBDHVN", b"TGCAYRSWMKVHDBN")


def revcomp(s):
    return s.encode().translate(COMP)[::-1].decode()


CODE = np.full(256, 4, dtype=np.int16)
for _i, _c in enumerate("ACGT"):
    CODE[ord(_c)] = _i

_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TABLE = np.full(125, ord("X"), dtype=np.uint8)
for _a, x in enumerate("TCAG"):
    for _b, y in enumerate("TCAG"):
        for _c, z in enumerate("TCAG"):
            TABLE[25 * "ACGT".index(x) + 5 * "ACGT".index(y) + "ACGT".index(z)] = \
                ord(_AA[16 * _a + 4 * _b + _c])


def encode(s):
    return CODE[np.frombuffer(s.encode(), dtype=np.uint8)]


def translate(codes, frame):
    n = (len(codes) - frame) // 3
    if n <= 0:
        return ""
    c = codes[frame:frame + 3 * n].reshape(n, 3)
    return TABLE[25 * c[:, 0] + 5 * c[:, 1] + c[:, 2]].tobytes().decode()


# ---------------------------------------------------------------- profiles
HMMS = {}


def load_hmms(pfam_dir):
    for name in ("PF01797", "PF05419"):
        with pyhmmer.plan7.HMMFile(os.path.join(pfam_dir, name + ".hmm")) as f:
            HMMS[name] = f.read()


def search(name, proteins):
    """Domain hits per input protein: list of (score, hmm_from, hmm_to, target_from)."""
    out = [[] for _ in proteins]
    if not proteins:
        return out
    abc = pyhmmer.easel.Alphabet.amino()
    seqs = [pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=p).digitize(abc)
            for i, p in enumerate(proteins) if p]
    if not seqs:
        return out
    block = pyhmmer.easel.DigitalSequenceBlock(abc, seqs)
    for hits in pyhmmer.hmmsearch([HMMS[name]], block, cpus=1, E=1e6, domE=1e6,
                                  Z=1.0, domZ=1.0, T=8.0, domT=8.0):
        for hit in hits:
            nm = hit.name
            i = int(nm.decode() if isinstance(nm, bytes) else nm)
            for d in hit.domains:
                if d.score >= 8.0:
                    al = d.alignment
                    out[i].append((d.score, al.hmm_from, al.hmm_to, al.target_from))
    return out


# ---------------------------------------------------------------- section 3 / 4 / 6 / 7
MOTIF = "TTCCGWTACCTGGCAC"
SIG = re.compile(r"(?=W[^*X]{3}[ST][^*X]{3}[FY][GS][FYLIVW][STRKNG][^*X]Q)")
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "W": "AT", "Y": "CT"}


def _allowed(pattern):
    m = np.zeros((len(pattern), 5), dtype=bool)
    for i, p in enumerate(pattern):
        for b in IUPAC[p]:
            m[i, "ACGT".index(b)] = True
    return m


MOTIF_F = _allowed(MOTIF)
# reverse complement of the motif: W stays W
MOTIF_R = _allowed("GTGCCAGGTAWCGGAA")


def motif_starts(seq):
    """Starts of all 16-letter windows that are a copy on either strand (<= 2 mismatches)."""
    if len(seq) < 16:
        return []
    c = encode(seq)
    w = np.lib.stride_tricks.sliding_window_view(c, 16)
    idx = np.arange(16)
    hit = np.zeros(len(w), dtype=bool)
    for m in (MOTIF_F, MOTIF_R):
        hit |= (16 - m[idx, w].sum(axis=1)) <= 2
    return np.nonzero(hit)[0].tolist()


def has_motif(s, after):
    lo = max(0, after - 16)
    return bool(motif_starts(s[lo:after + 500 + 16]))


def has_tail(s, after):
    t = s[max(0, after - 80):min(len(s), after + 40)]
    left, right = "TCTYGC", "AGACTTGT"
    lm = [sum(t[i + k] not in IUPAC[p] for k, p in enumerate(left))
          for i in range(len(t) - 5)]
    rm = [sum(t[i + k] != p for k, p in enumerate(right)) for i in range(len(t) - 7)]
    for i, a in enumerate(lm):
        if a > 2:
            continue
        for gap in (2, 3, 4, 5):
            j = i + 6 + gap
            if j < len(rm) and a + rm[j] <= 2:
                return True
    return False


def signatures(s):
    """All signature matches with a downstream stop on the oriented sequence s."""
    codes = encode(s)
    found = []
    for frame in range(3):
        prot = translate(codes, frame)
        nearest = {}  # stop codon -> last (nearest) match reaching it
        for m in SIG.finditer(prot):
            k = prot.find("*", m.start() + 14)
            if k >= 0:
                nearest[k] = m.start()
        for k, i in nearest.items():
            first = prot.rfind("*", 0, i) + 1
            sig_start = frame + 3 * i
            found.append((sig_start, sig_start + 42, frame + 3 * k, prot[first:k]))
    return found


def y1_frames(s, after):
    lo = max(0, after - 150)
    stretch = s[lo:min(len(s), after + 2000)]
    n = len(stretch)
    frames = []
    for strand, t in (("+", stretch), ("-", revcomp(stretch))):
        codes = encode(t)
        for f in range(3):
            segs = translate(codes, f).split("*")
            pos = 0
            for i, seg in enumerate(segs):
                if len(seg) >= 25:
                    b0 = f + 3 * pos
                    b1 = b0 + 3 * len(seg)
                    small = b0 if strand == "+" else n - b1
                    frames.append((strand, lo + small - after,
                                   i == 0 or i == len(segs) - 1, t[b0:b1], seg))
                pos += len(seg) + 1
    return frames


def y1_state(frames, hits):
    cut = remnant = False
    for (strand, fs, is_open, nt, _), hs in zip(frames, hits):
        for score, h0, h1, t0 in hs:
            if strand == "-" and score >= 23.0 and h1 - h0 + 1 >= 100 and fs <= 500:
                if is_open:
                    cut = True
                elif any(nt[3 * c:3 * c + 3] in ("ATG", "GTG", "TTG") for c in range(t0)):
                    return "intact"
            if score >= 15.0 and fs <= 1000:
                remnant = True
    return "cut" if cut else "remnant" if remnant else "none"


# ---------------------------------------------------------------- per genome
def read_fasta(path):
    with gzip.open(path, "rt") as f:
        text = f.read()
    for rec in text.split(">")[1:]:
        head, _, body = rec.partition("\n")
        parts = head.split()
        yield (parts[0] if parts else ""), "".join(body.split()).upper()


def genome_loci(job):
    accession, species, data_dir = job
    files = sorted(glob.glob(os.path.join(data_dir, "genomes", accession, "*_genomic.fna.gz")))
    if len(files) != 1:
        raise RuntimeError(f"{accession}: {len(files)} genomic fasta files")
    cands = []
    for contig, seq in read_fasta(files[0]):
        for strand in "+-":
            s = seq if strand == "+" else revcomp(seq)
            for sig_start, sig_end, stop, prot in signatures(s):
                cands.append((contig, strand, s, sig_start, sig_end, stop, prot))
    gun = search("PF05419", [c[6] for c in cands])
    loci = []
    for (contig, strand, s, sig_start, sig_end, stop, _), hs in zip(cands, gun):
        if not hs or max(h[0] for h in hs) < 29.2:
            continue
        after = stop + 3
        frames = y1_frames(s, after)
        hits = search("PF01797", [f[4] for f in frames])
        ws = max(0, sig_end - 800)
        loci.append(dict(
            accession=accession, species=species, contig=contig, strand=strand,
            sig_pos=sig_start if strand == "+" else len(s) - sig_start,
            gun4_score=max(h[0] for h in hs), sig_to_stop=stop - sig_end,
            y1_state=y1_state(frames, hits), motif=int(has_motif(s, after)),
            tail=int(has_tail(s, after)),
            window=s[ws:min(len(s), after + 900)], S=sig_end - ws, A=after - ws))
    return loci


# ---------------------------------------------------------------- section 8
K = 12


def word_index(s):
    words = [s[i:i + K] for i in range(len(s) - K + 1)]
    index = {}
    for i, w in enumerate(words):
        index.setdefault(w, []).append(i)
    return words, index


def maximal_matches(a, b, wa, ib):
    na, nb = len(a), len(b)
    out = []
    for i, w in enumerate(wa):
        js = ib.get(w)
        if js is None:
            continue
        for j in js:
            if i and j and a[i - 1] == b[j - 1]:
                continue
            n = K
            while i + n < na and j + n < nb and a[i + n] == b[j + n]:
                n += 1
            out.append((i, j, n))
    return out


def chain(matches):
    """Best chain; returns the matches as (start_a, start_b, length) after shortening."""
    matches = sorted(matches)
    m = len(matches)
    if not m:
        return []
    arr = np.array(matches, dtype=np.int64)
    a, b, n = arr[:, 0], arr[:, 1], arr[:, 2]
    ea, eb = a + n, b + n
    best = np.zeros(m, dtype=np.int64)
    prev = [-1] * m
    cut = [0] * m
    for i in range(m):
        best[i] = n[i]
        if not i:
            continue
        ov = np.maximum(np.maximum(ea[:i] - a[i], eb[:i] - b[i]), 0)
        ok = (a[:i] < a[i]) & (b[:i] < b[i]) & (ov < n[i])
        if not ok.any():
            continue
        val = np.where(ok, best[:i] + n[i] - ov, -1)
        j = int(val.argmax())
        if val[j] > n[i]:
            best[i] = val[j]
            prev[i] = j
            cut[i] = int(ov[j])
    i = int(best.argmax())
    out = []
    while i >= 0:
        s, t, length = matches[i]
        out.append((s + cut[i], t + cut[i], length - cut[i]))
        i = prev[i]
    return out[::-1]


def edit_distance(x, y):
    """Unit-cost edit distance (Myers / Hyyro bit-parallel)."""
    if not x:
        return len(y)
    if not y:
        return len(x)
    peq = {}
    for i, c in enumerate(x):
        peq[c] = peq.get(c, 0) | (1 << i)
    m = len(x)
    mask = (1 << m) - 1
    last = 1 << (m - 1)
    pv, mv, score = mask, 0, m
    for c in y:
        eq = peq.get(c, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (~(xh | pv) & mask)
        mh = pv & xh
        if ph & last:
            score += 1
        elif mh & last:
            score -= 1
        ph = ((ph << 1) | 1) & mask
        mh = (mh << 1) & mask
        pv = mh | (~(xv | ph) & mask)
        mv = ph & xv
    return score


def smith_waterman(x, y):
    """Local score: match +1, mismatch -1, gap -2 per letter."""
    if min(len(x), len(y)) < 4:
        return 0
    yb = np.frombuffer(y.encode(), dtype=np.uint8)
    ramp = 2 * np.arange(len(y) + 1)
    h = np.zeros(len(y) + 1, dtype=np.int64)
    top = 0
    for c in x.encode():
        t = np.zeros_like(h)
        t[1:] = np.maximum(np.maximum(h[:-1] + np.where(yb == c, 1, -1), h[1:] - 2), 0)
        h = np.maximum.accumulate(t + ramp) - ramp
        top = max(top, int(h.max()))
    return top


def make_events(a, b, ch):
    """Events as (a0, a1, b0, b1, ed); also the unsplit gaps for carrying positions."""
    events = []
    for (s, t, n), (s2, t2, _) in zip(ch, ch[1:]):
        a0, b0, a1, b1 = s + n, t + n, s2, t2
        xa, xb = a[a0:a1], b[b0:b1]
        if not xa and not xb:
            continue
        ed = edit_distance(xa, xb)
        size = len(xa)
        if size == len(xb) and size > 1:
            mism = [k for k in range(size) if xa[k] != xb[k]]
            if len(mism) == ed and len(mism) < size / 2:
                events.extend((a0 + k, a0 + k + 1, b0 + k, b0 + k + 1, 1) for k in mism)
                continue
        events.append((a0, a1, b0, b1, ed))
    return events


def carry(p, side, ch, events, is_end):
    """Carry boundary p of window `side` (0 or 1) to the other window."""
    other = 1 - side
    for m in ch:
        if m[side] <= p < m[side] + m[2]:
            return m[other] + p - m[side]
    for e in events:
        if e[2 * side] <= p < e[2 * side + 1]:
            return e[2 * other + 1] if is_end else e[2 * other]
    # not in a match or event: an identical letter of a split stretch, or outside the
    # chained span; follow the diagonal of the last chosen match that starts before p
    ref = ch[0]
    for m in ch:
        if m[side] <= p:
            ref = m
    return ref[other] + p - ref[side]


def flank_ok(events, ch, p, q, left):
    """Is the flank at boundary (p, q) covered and does it hold at most 2 differences?"""
    start_a, start_b = ch[0][0], ch[0][1]
    end_a, end_b = ch[-1][0] + ch[-1][2], ch[-1][1] + ch[-1][2]
    if left:
        if start_a > p - 600 or start_b > q - 600:
            return False
    elif end_a < p + 600 or end_b < q + 600:
        return False
    total = 0
    for a0, a1, b0, b1, ed in events:
        if left:
            if a1 > p or b1 > q:
                continue
            near_a = a1 > p - 600 if a1 > a0 else a0 >= p - 600
            near_b = b1 > q - 600 if b1 > b0 else b0 >= q - 600
        else:
            if a0 < p or b0 < q:
                continue
            near_a = a0 < p + 600 if a1 > a0 else a0 <= p + 600
            near_b = b0 < q + 600 if b1 > b0 else b0 <= q + 600
        if near_a or near_b:
            total += ed
            if total > 2:
                return False
    return True


def compare(x, y, ix=None, iy=None):
    """x, y = (window, S, A). Returns None (not comparable) or (replacement, len_x, len_y)."""
    a, b = x[0], y[0]
    wa, da = ix or word_index(a)
    wb, db = iy or word_index(b)
    # Safe early exit: chosen letters are distinct positions of `a` lying in shared words.
    shared = da.keys() & db.keys()
    if not shared:
        return None
    covered = reach = 0
    for i in sorted(i for w in shared for i in da[w]):
        covered += i + K - max(i, reach)
        reach = i + K
    if covered < 600:
        return None
    ch = chain(maximal_matches(a, b, wa, db))
    if sum(m[2] for m in ch) < 600:
        return None
    events = make_events(a, b, ch)

    lo = [x[1], y[1]]
    hi = [x[2], y[2]]
    for side, w in ((1, y), (0, x)):
        other = 1 - side
        lo[other] = min(lo[other], carry(w[1], side, ch, events, False))
        hi[other] = max(hi[other], carry(w[2], side, ch, events, True))

    def inside(e):
        return lo[0] <= e[0] and e[1] <= hi[0] and lo[1] <= e[2] and e[3] <= hi[1]

    changed = True
    while changed:
        changed = False
        for e in events:
            touches = (max(lo[0], e[0]) < min(hi[0], e[1]) or
                       max(lo[1], e[2]) < min(hi[1], e[3]))
            if touches and not inside(e):
                lo = [min(lo[0], e[0]), min(lo[1], e[2])]
                hi = [max(hi[0], e[1]), max(hi[1], e[3])]
                changed = True

    best = None
    for e in events:
        a0, a1, b0, b1, _ = e
        la, lb = a1 - a0, b1 - b0
        if la < 12 or lb < 12 or not inside(e):
            continue
        xa, xb = a[a0:a1], b[b0:b1]
        if any(c not in "ACGT" for c in xa + xb):
            continue
        if not (flank_ok(events, ch, a0, b0, True) and flank_ok(events, ch, a1, b1, False)):
            continue
        if not smith_waterman(xa, xb) < 0.5 * min(la, lb):
            continue
        if best is None or la + lb > best[0] + best[1]:
            best = (la, lb)
    if best:
        return (1,) + best
    if flank_ok(events, ch, lo[0], lo[1], True) and flank_ok(events, ch, hi[0], hi[1], False):
        return (0, 0, 0)
    return None


# ---------------------------------------------------------------- pairs
HAPS = {}
INDEX = {}


def init_compare(haps):
    HAPS.update(haps)


def index_of(sp, i):
    key = (sp, i)
    if key not in INDEX:
        INDEX[key] = word_index(HAPS[sp][i][0][0])
    return INDEX[key]


def compare_row(job):
    sp, i = job
    haps = HAPS[sp]
    x, mx = haps[i]
    out = []
    for j in range(i + 1, len(haps)):
        y, my = haps[j]
        genomes = {m[0] for m in mx} | {m[0] for m in my}
        if len(genomes) < 2:
            continue
        r = compare(x, y, index_of(sp, i), index_of(sp, j))
        if r:
            out.append((j, r))
    return sp, i, out


def locus_class(p, q):
    states = (p["y1_state"], q["y1_state"])
    for c in ("intact", "cut", "remnant"):
        if c in states:
            return c
    return "motif" if p["motif"] or q["motif"] else "none"


def key_of(l):
    return (l["accession"], l["contig"], l["sig_pos"])


def run(listing, data_dir, out_dir):
    t0 = time.time()
    with open(listing, encoding="utf-8") as f:
        header = f.readline().rstrip("\r\n").split("\t")
        ia, isp = header.index("accession"), header.index("species")
        jobs = []
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) > max(ia, isp):
                jobs.append((parts[ia], parts[isp], data_dir))
    pfam = os.path.join(data_dir, "pfam")
    with Pool(WORKERS, initializer=load_hmms, initargs=(pfam,)) as pool:
        loci = [l for res in pool.map(genome_loci, jobs, chunksize=1) for l in res]
    loci.sort(key=lambda l: (l["accession"], l["contig"], l["sig_pos"], l["strand"]))
    print(f"{len(jobs)} genomes, {len(loci)} loci, {time.time() - t0:.0f} s", flush=True)

    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "loci.tsv"), "w", newline="\n") as f:
        cols = ["accession", "contig", "strand", "sig_pos", "gun4_score", "sig_to_stop",
                "y1_state", "motif", "tail"]
        f.write("\t".join(cols) + "\n")
        for l in loci:
            f.write("\t".join(f"{l[c]:.1f}" if c == "gun4_score" else str(l[c])
                              for c in cols) + "\n")

    # haplotypes per species, ordered by their smallest member (loci are already sorted)
    groups = {}
    for l in loci:
        groups.setdefault(l["species"], {}).setdefault(
            (l["window"], l["S"], l["A"]), []).append(l)
    haps = {sp: [(k, [(l["accession"], l) for l in v]) for k, v in g.items()]
            for sp, g in groups.items()}

    pairs = []

    def add(sp, p, q, rep, lp, lq):
        if p["accession"] == q["accession"]:
            return
        if key_of(q) < key_of(p):
            p, q, lp, lq = q, p, lq, lp
        pairs.append((sp,) + key_of(p) + key_of(q) + (locus_class(p, q), rep,
                     lp if rep else "", lq if rep else ""))

    for sp, hl in haps.items():
        for (window, S, A), members in hl:
            if S >= 600 and len(window) - A >= 600:
                for i, (_, p) in enumerate(members):
                    for _, q in members[i + 1:]:
                        add(sp, p, q, 0, 0, 0)

    rows = [(sp, i) for sp, hl in haps.items() for i in range(len(hl) - 1)]
    print(f"{sum(len(h) for h in haps.values())} haplotypes, "
          f"{sum(len(h) * (len(h) - 1) // 2 for h in haps.values())} haplotype pairs", flush=True)
    with Pool(WORKERS, initializer=init_compare, initargs=(haps,)) as pool:
        for sp, i, out in pool.imap_unordered(compare_row, rows, chunksize=1):
            for j, (rep, lx, ly) in out:
                for _, p in haps[sp][i][1]:
                    for _, q in haps[sp][j][1]:
                        add(sp, p, q, rep, lx, ly)
    pairs.sort(key=lambda r: r[:7])

    with open(os.path.join(out_dir, "pairs.tsv"), "w", newline="\n") as f:
        f.write("species\taccession_a\tcontig_a\tsig_pos_a\taccession_b\tcontig_b\tsig_pos_b"
                "\tclass\treplacement\tletters_a\tletters_b\n")
        for r in pairs:
            f.write("\t".join(map(str, r)) + "\n")

    with open(os.path.join(out_dir, "species.tsv"), "w", newline="\n") as f:
        f.write("class\tspecies_with_comparable_pair\tspecies_with_replacement\n")
        for c in CLASSES:
            comparable = {r[0] for r in pairs if r[7] == c}
            replaced = {r[0] for r in pairs if r[7] == c and r[8] == 1}
            f.write(f"{c}\t{len(comparable)}\t{len(replaced)}\n")
    print(f"{len(pairs)} pairs, {sum(r[8] for r in pairs)} with replacement, "
          f"total {time.time() - t0:.0f} s", flush=True)


# ---------------------------------------------------------------- self-test
def selftest():
    rng = random.Random(1)

    def rand(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    def mutate(s, positions):
        t = list(s)
        for p in positions:
            t[p] = "ACGT"[("ACGT".index(t[p]) + 1) % 4]
        return "".join(t)

    base = MOTIF.replace("W", "A")
    for n, expect in ((2, True), (3, False)):
        copy = mutate(base, [0, 8, 15][:n])
        for s in (copy, revcomp(copy)):
            assert (0 in motif_starts(s)) == expect, ("motif", n)
    assert motif_starts(base[:5] + "C" + base[6:]) == [0]

    codon = {}
    for x in "ACGT":
        for y in "ACGT":
            for z in "ACGT":
                codon.setdefault(translate(encode(x + y + z), 0), x + y + z)
    nt = "".join(codon[c] for c in "MAWAAASAAAFGLSAQAAA") + "TAA"
    seq = "CC" + nt + "CC"
    for s in (seq, revcomp(revcomp(seq))):
        got = [g[:3] for g in signatures(s)]
        assert got == [(8, 50, 59)], got
    minus = revcomp(seq)
    assert [g[:3] for g in signatures(revcomp(minus))] == [(8, 50, 59)]
    assert not signatures(minus)

    w = rand(1800)
    S, A = 800, 900
    x = (w[:830] + rand(40) + w[830:], S, A + 40)
    y = (w[:830] + rand(55) + w[830:], S, A + 55)
    r = compare(x, y)
    assert r and r[0] == 1 and 30 <= r[1] <= 40 and 45 <= r[2] <= 55, ("replacement", r)
    r = compare((w, S, A), (w[:850] + rand(55) + w[850:], S, A + 55))
    assert r == (0, 0, 0), ("insertion", r)
    r = compare((w, S, A), (mutate(w, [500, 600, 700]), S, A))
    assert r is None, ("three differences", r)
    r = compare((w, S, A), (mutate(w, [500, 700]), S, A))
    assert r == (0, 0, 0), ("two differences", r)

    assert edit_distance("ACGTACGT", "ACTACGGT") == 2
    assert smith_waterman("ACGTACGT", "ACGTACGT") == 8
    assert smith_waterman("ACGTTACGT", "ACGTACGT") == 6
    for _ in range(200):
        p, q = rand(rng.randint(1, 80)), rand(rng.randint(1, 80))
        row = list(range(len(q) + 1))
        for i, c in enumerate(p, 1):
            new = [i]
            for j, d in enumerate(q, 1):
                new.append(min(row[j] + 1, new[-1] + 1, row[j - 1] + (c != d)))
            row = new
        assert edit_distance(p, q) == row[-1]
    print("selftest passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        selftest()
    elif len(sys.argv) == 4:
        run(*sys.argv[1:])
    else:
        sys.exit(__doc__)
