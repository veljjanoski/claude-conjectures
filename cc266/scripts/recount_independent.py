#!/usr/bin/env python3
"""Independent recount of matched-spacer length changes (stdlib only)."""
import sys, os, gzip, glob, math
from collections import Counter, defaultdict
from multiprocessing import Pool

TYPES = ["divergent", "tandem", "convergent"]


def parse_attrs(s):
    d = {}
    for part in s.strip().split(";"):
        if not part:
            continue
        if "=" in part:
            k, v = part.split("=", 1)
            d[k.strip()] = v.strip()
    return d


def load_fasta(path):
    prot = {}
    cur = None
    buf = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if cur is not None:
                    prot.setdefault(cur, "".join(buf))
                w = line[1:].split()
                cur = w[0] if w else ""
                buf = []
            elif cur is not None:
                buf.append(line.strip())
    if cur is not None:
        prot.setdefault(cur, "".join(buf))
    return prot


def load_genome(acc, data_dir):
    d = os.path.join(data_dir, "genomes", acc)
    gffs = glob.glob(os.path.join(d, "*_genomic.gff.gz"))
    faas = glob.glob(os.path.join(d, "*_protein.faa.gz"))
    if len(gffs) != 1 or len(faas) != 1:
        raise FileNotFoundError(acc)
    prot = load_fasta(faas[0])
    clen = {}
    genes = []  # dicts
    cds_by_parent = defaultdict(list)
    repeats = defaultdict(list)
    with gzip.open(gffs[0], "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##sequence-region"):
                w = line.split()
                if len(w) >= 4:
                    try:
                        clen[w[1]] = int(w[3])
                    except ValueError:
                        pass
                continue
            if line.startswith("#"):
                continue
            c = line.split("\t")
            if len(c) < 9:
                continue
            typ = c[2]
            try:
                s = int(c[3]); e = int(c[4])
            except ValueError:
                continue
            if typ in ("gene", "pseudogene"):
                a = parse_attrs(c[8])
                genes.append(dict(contig=c[0], start=s, end=e, strand=c[6],
                                  type=typ, attrs=a, id=a.get("ID", "")))
            elif typ == "CDS":
                a = parse_attrs(c[8])
                p = a.get("Parent")
                if p is not None:
                    cds_by_parent[p].append(a)
            elif typ in ("direct_repeat", "repeat_region"):
                repeats[c[0]].append((s, e))
    # intactness
    for g in genes:
        g["seq"] = None
        a = g["attrs"]
        if g["type"] != "gene":
            continue
        if a.get("gene_biotype") != "protein_coding":
            continue
        if a.get("pseudo") == "true" or a.get("partial") == "true":
            continue
        cl = cds_by_parent.get(g["id"], []) if g["id"] else []
        if len(cl) != 1:
            continue
        ca = cl[0]
        if ca.get("pseudo") == "true" or ca.get("partial") == "true":
            continue
        pid = ca.get("protein_id")
        if not pid:
            continue
        sq = prot.get(pid)
        if not sq:
            continue
        g["seq"] = sq
    # order & neighbour pairs
    bycontig = defaultdict(list)
    for g in genes:
        bycontig[g["contig"]].append(g)
    pairs = {}  # (id(left), id(right)) -> (left, right)
    for ctg, lst in bycontig.items():
        lst.sort(key=lambda g: (g["start"], g["end"], g["id"]))
        maxend = None
        for i in range(len(lst) - 1):
            L, R = lst[i], lst[i + 1]
            if (maxend is None or L["end"] > maxend) and R["end"] > L["end"]:
                pairs[(id(L), id(R))] = (L, R)
            maxend = L["end"] if maxend is None else max(maxend, L["end"])
    return dict(genes=genes, clen=clen, repeats=repeats, pairs=pairs)


def kmer_sets(intact):
    sets = []
    for g in intact:
        s = g["seq"]
        sets.append({s[i:i + 5] for i in range(len(s) - 4)})
    return sets


def best_matches(setsX, setsY, common):
    """for each x, index of y with unique top score, else None; plus scores."""
    idx = defaultdict(list)
    for j, ks in enumerate(setsY):
        for k in ks:
            if k not in common:
                idx[k].append(j)
    res = []
    for ks in setsX:
        cnt = Counter()
        for k in ks:
            if k in common:
                continue
            l = idx.get(k)
            if l:
                cnt.update(l)
        if not cnt:
            res.append((None, 0))
            continue
        top = max(cnt.values())
        winners = [j for j, v in cnt.items() if v == top]
        res.append((winners[0], top) if len(winners) == 1 else (None, top))
    return res


def process_pair(args):
    pid, acc_a, acc_b, data_dir = args
    A = load_genome(acc_a, data_dir)
    B = load_genome(acc_b, data_dir)
    ia = [g for g in A["genes"] if g["seq"]]
    ib = [g for g in B["genes"] if g["seq"]]
    sa = kmer_sets(ia)
    sb = kmer_sets(ib)
    fa = Counter(); fb = Counter()
    for s in sa:
        fa.update(s)
    for s in sb:
        fb.update(s)
    common = {k for k, v in fa.items() if v > 20} | {k for k, v in fb.items() if v > 20}
    ba = best_matches(sa, sb, common)
    bb = best_matches(sb, sa, common)
    # orthologs and scores
    orth = {}  # id(a gene) -> (b gene, score, minsize)
    for i, (j, sc) in enumerate(ba):
        if j is None or sc < 1:
            continue
        if bb[j][0] == i:
            orth[id(ia[i])] = (ib[j], sc, min(len(sa[i]), len(sb[j])))
    out = Counter()
    for (lid, rid), (L, R) in A["pairs"].items():
        if L["seq"] is None or R["seq"] is None:
            continue
        oL = orth.get(id(L)); oR = orth.get(id(R))
        if not oL or not oR:
            continue
        L2, R2 = oL[0], oR[0]
        bl = br = None
        if (id(L2), id(R2)) in B["pairs"]:
            if L2["strand"] == L["strand"] and R2["strand"] == R["strand"]:
                bl, br = L2, R2
        elif (id(R2), id(L2)) in B["pairs"]:
            if L2["strand"] != L["strand"] and R2["strand"] != R["strand"]:
                bl, br = R2, L2
        if bl is None:
            continue
        gapA = R["start"] - L["end"] - 1
        gapB = br["start"] - bl["end"] - 1
        if not (30 <= gapA <= 700 and 30 <= gapB <= 700):
            continue
        if A["clen"].get(L["contig"], 0) < 20000 or B["clen"].get(bl["contig"], 0) < 20000:
            continue
        flagged = False
        lo, hi = L["end"] + 1, R["start"] - 1
        for (s, e) in A["repeats"].get(L["contig"], ()):
            if s <= hi and e >= lo:
                flagged = True; break
        if not flagged:
            lo, hi = bl["end"] + 1, br["start"] - 1
            for (s, e) in B["repeats"].get(bl["contig"], ()):
                if s <= hi and e >= lo:
                    flagged = True; break
        if flagged:
            continue
        if min(5 * oL[1] >= oL[2], 5 * oR[1] >= oR[2]) is False:
            continue
        if not (5 * oL[1] >= oL[2] and 5 * oR[1] >= oR[2]):
            continue
        sl, sr = L["strand"], R["strand"]
        if sl == "-" and sr == "+":
            t = "divergent"
        elif sl == "+" and sr == "-":
            t = "convergent"
        elif sl == sr and sl in "+-":
            t = "tandem"
        else:
            continue
        d = abs(gapA - gapB)
        if 1 <= d <= 100:
            out[(t, d)] += 1
    return pid, out


# ---------- regressions ----------
def solve(M, v):
    n = len(v)
    a = [row[:] + [v[i]] for i, row in enumerate(M)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(a[r][c]))
        if abs(a[p][c]) < 1e-300:
            raise ZeroDivisionError("singular")
        a[c], a[p] = a[p], a[c]
        for r in range(c + 1, n):
            f = a[r][c] / a[c][c]
            for k in range(c, n + 1):
                a[r][k] -= f * a[c][k]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (a[i][n] - sum(a[i][k] * x[k] for k in range(i + 1, n))) / a[i][i]
    return x


def design(d):
    ld = math.log(d)
    return [1.0, ld, ld * ld, math.cos(2 * math.pi * d / 11.2)]


def fit_glm(X, y, n_tr, kind):
    p = 4
    def ll(b):
        t = 0.0
        for xi, yi, ni in zip(X, y, n_tr):
            eta = sum(b[k] * xi[k] for k in range(p))
            if kind == "pois":
                t += yi * eta - math.exp(eta) - math.lgamma(yi + 1)
            else:
                t += yi * eta - ni * (max(eta, 0) + math.log1p(math.exp(-abs(eta))))
        return t
    b = [0.0] * p
    if kind == "pois":
        b[0] = math.log(max(sum(y) / len(y), 1e-9))
    cur = ll(b)
    for _ in range(200):
        g = [0.0] * p
        H = [[0.0] * p for _ in range(p)]
        for xi, yi, ni in zip(X, y, n_tr):
            eta = sum(b[k] * xi[k] for k in range(p))
            if kind == "pois":
                mu = math.exp(eta); w = mu; r = yi - mu
            else:
                pr = 1 / (1 + math.exp(-eta)); w = ni * pr * (1 - pr); r = yi - ni * pr
            for a in range(p):
                g[a] += r * xi[a]
                for c in range(p):
                    H[a][c] += w * xi[a] * xi[c]
        step = solve(H, g)
        s = 1.0
        while s > 1e-10:
            nb = [b[k] + s * step[k] for k in range(p)]
            nl = ll(nb)
            if nl >= cur - 1e-12:
                break
            s /= 2
        delta = max(abs(s * st) for st in step)
        b, cur = nb, nl
        if delta < 1e-11:
            break
    return b


def main():
    argv = sys.argv[1:]
    pairs_tsv, data_dir, out_path = argv[0], argv[1], argv[2]
    want = set(argv[3:])
    jobs = []
    with open(pairs_tsv, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\r\n").split("\t")
        ip, ia, ib = hdr.index("pair_id"), hdr.index("acc_a"), hdr.index("acc_b")
        for line in f:
            c = line.rstrip("\r\n").split("\t")
            if len(c) <= max(ip, ia, ib):
                continue
            if want and c[ip] not in want:
                continue
            ok = True
            for acc in (c[ia], c[ib]):
                dd = os.path.join(data_dir, "genomes", acc)
                if len(glob.glob(os.path.join(dd, "*_genomic.gff.gz"))) != 1 or \
                   len(glob.glob(os.path.join(dd, "*_protein.faa.gz"))) != 1:
                    ok = False
            if ok:
                jobs.append((c[ip], c[ia], c[ib], data_dir))
    with Pool(10) as pool:
        results = pool.map(process_pair, jobs, chunksize=1)
    results.sort(key=lambda r: r[0])
    pooled = {t: Counter() for t in TYPES}
    with open(out_path, "w", newline="\n") as o:
        o.write("pair_id\ttype\td\tn\n")
        for pid, cnt in results:
            for t in TYPES:
                for d in sorted(dd for (tt, dd) in cnt if tt == t):
                    n = cnt[(t, d)]
                    o.write(f"{pid}\t{t}\t{d}\t{n}\n")
                    pooled[t][d] += n
    print(f"pairs processed: {len(results)}")
    for t in TYPES:
        print(f"total {t} 4<=d<=70: {sum(pooled[t][d] for d in range(4, 71))}")
    for t in TYPES:
        ds = list(range(4, 71))
        X = [design(d) for d in ds]
        y = [pooled[t][d] for d in ds]
        b = fit_glm(X, y, y, "pois")
        print(f"A({t}) = {b[3]:.6f}")
    for lo, hi in ((7, 60), (15, 60)):
        X = []; y = []; nt = []
        for d in range(lo, hi + 1):
            dv, cv = pooled["divergent"][d], pooled["convergent"][d]
            if dv + cv == 0:
                continue
            X.append(design(d)); y.append(dv); nt.append(dv + cv)
        b = fit_glm(X, y, nt, "logit")
        print(f"E (d={lo}..{hi}) = {b[3]:.6f}")


if __name__ == "__main__":
    main()
