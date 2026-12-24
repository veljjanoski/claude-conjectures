"""Known-answer control: plant genes with a known layout in real genomes and
see what the search calls them.

For every genome with a near-complete ordinary gene (the best-scoring one is
used), that gene is copied into the same genome at random places in these
forms:

  ordinary       the gene as it is                          (must stay ordinary)
  tandem0        two copies back to back                    (must not be permuted)
  tandem20       two copies with 20 random letters between  (must not be permuted)
  perm<P>        permuted: the part from profile position P on comes first,
                 for P in BREAKS                            (should be permuted)
  perm47_loop    as perm47, with 4 letters between the two parts

For every genome whose best-scoring near-complete gene is permuted:

  as_found       the gene as it is                          (should be permuted)
  unpermuted     its two parts swapped back into ordinary order (must be ordinary)

The whole changed genome is searched again, so scores and E-values are what a
real gene of that kind would get in that genome.

Usage:
    python -I planted.py LIST.tsv DATA_DIR HITS_PREFIX PROFILE_x2.hmm OUT.tsv [WORKERS] [draw=N]
"""
import csv
import random
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import classify  # noqa: E402
import fives     # noqa: E402
import scan      # noqa: E402

SEED = 143
BREAKS = [15, 30, 47, 65, 80, 95, 105]
MIN_COVERED = 100
SPACING = 1500        # letters between two planted genes
KEEP_AWAY = 500       # from the genome's own 5S-like hits and from contig ends
L = 120
_hmm = None


def letter_index(hit, position):
    """Number of letters of the hit that come before profile position
    `position` (in the hit's own numbering, 1..2L)."""
    letters, pos = 0, hit["hmm_from"]
    for h, t in zip(hit["hmm_text"], hit["target_text"]):
        if h == ".":
            letters += 1
            continue
        if pos >= position:
            return letters
        if t != "-":
            letters += 1
        pos += 1
    return letters


def constructs(hit, call, rng):
    """{name: sequence} for one gene."""
    g = hit["seq"]
    if call == "permuted":
        k = letter_index(hit, L + 1)
        return {"as_found": g, "unpermuted": g[k:] + g[:k]}
    # an ordinary gene may sit in copy 2 of the profile (even with a few
    # letters reaching back into the end of copy 1): number it from there
    in_copy2 = sum(1 for p in hit["positions"] if p > L)
    shift = L if in_copy2 > len(hit["positions"]) - in_copy2 else 0
    spacer = "".join(rng.choice("ACGT") for _ in range(20))
    out = {"ordinary": g, "tandem0": g + g, "tandem20": g + spacer + g}
    for p in BREAKS:
        k = letter_index(hit, p + shift)
        # a gene whose lined-up part starts after position p (or ends before
        # it) cannot be cut there: that construct is left out for this genome
        if 0 < k < len(g):
            out[f"perm{p}"] = g[k:] + g[:k]
    k = letter_index(hit, 47 + shift)
    if 0 < k < len(g):
        out["perm47_loop"] = g[k:] + "TTCG" + g[:k]
    return out


def plant(contigs, hits, pieces, rng):
    """Insert the pieces at random places of the genome (contigs drawn in
    proportion to their length), at least SPACING letters from each other and
    KEEP_AWAY letters from 5S-like hits and from contig ends. Returns (new
    contigs, {label: (contig, start, end)}) or None if there is no room."""
    usable = [(n, s) for n, s in contigs if len(s) >= 2 * KEEP_AWAY + 400]
    if not usable:
        return None
    weights = [len(s) for _, s in usable]
    taken = {}
    for h in hits:
        taken.setdefault(h["contig"], []).append((h["start"] - KEEP_AWAY, h["end"] + KEEP_AWAY))
    spots = {}
    count = 0
    for _ in range(20000):
        if count == len(pieces):
            break
        name, seq = rng.choices(usable, weights)[0]
        x = rng.randrange(KEEP_AWAY, len(seq) - KEEP_AWAY)
        if any(a <= x <= b for a, b in taken.get(name, ())):
            continue
        if any(abs(x - y) < SPACING for y in spots.get(name, ())):
            continue
        if "N" in seq[x - 200:x + 200]:
            continue
        spots.setdefault(name, []).append(x)
        count += 1
    if count < len(pieces):
        return None
    labels = iter(pieces.items())
    where, changed = {}, {}
    for name in spots:                       # contigs in the order first drawn
        seq = dict(usable)[name]
        out, last, added = [], 0, 0
        for x in sorted(spots[name]):
            label, piece = next(labels)
            if rng.random() < 0.5:
                piece = fives.revcomp(piece)
            out.append(seq[last:x])
            where[label] = (name, x + added, x + added + len(piece))
            out.append(piece)
            added += len(piece)
            last = x
        out.append(seq[last:])
        changed[name] = "".join(out)
    return [(n, changed.get(n, s)) for n, s in contigs], where


def best_gene(hits):
    """The best-scoring hit of the genome that is a near-complete gene
    (ordinary or permuted, at least MIN_COVERED positions, no unknown
    letters), and its call. None if there is no such hit."""
    best = None
    for h in hits:
        loc = fives.chain([h], L)[0]
        call = fives.call_locus(loc, L)
        if call not in ("ordinary", "permuted") or loc["covered"] < MIN_COVERED:
            continue
        if "N" in h["seq"]:
            continue
        if best is None or h["bits"] > best[0]["bits"]:
            best = (h, call)
    return best


def init(hmm_path):
    global _hmm
    _hmm = fives.load_hmm(hmm_path)


def work(job):
    acc, path, hits, draw = job
    gene = best_gene(hits)
    if gene is None or path is None:
        return []
    hit, call = gene
    rng = random.Random(f"{SEED}:{acc}:{draw}")
    contigs = fives.read_fasta(path)
    pieces = constructs(hit, call, rng)
    got = plant(contigs, hits, pieces, rng)
    if got is None:
        return [[acc, call, "-", "no_room", "", "", "", ""]]
    new, where = got
    loci = fives.chain(fives.search(_hmm, new), L)
    rows = []
    for label, (contig, a, b) in where.items():
        over = [x for x in loci if x["contig"] == contig and x["start"] < b and x["end"] > a]
        calls = sorted({fives.call_locus(x, L) for x in over})
        top = max(over, key=lambda x: x["bits"]) if over else None
        if "permuted" in calls:
            result = "permuted"
        elif not calls or calls == ["weak"]:
            result = "not_found"
        else:
            result = "+".join(c for c in calls if c != "weak")
        rows.append([acc, call, label, result, top["bits"] if top else "",
                     top["first"] if top else "", top["last"] if top else "", len(over)])
    return rows


def main():
    listing, data_dir, prefix, hmm_path, out_path = sys.argv[1:6]
    opts = sys.argv[6:]
    workers = min(int(next((o for o in opts if o.isdigit()), "4")), 6)
    draw = int(next((o.split("=")[1] for o in opts if o.startswith("draw=")), "0"))
    hits, status = classify.load_hits(prefix)
    with open(listing, newline="", encoding="utf-8") as fh:
        accs = sorted({r["accession"] for r in csv.DictReader(fh, delimiter="\t")})
    jobs = [(a, scan.genome_path(data_dir, a), hits.get(a, []), draw) for a in accs if a in status]
    done = 0
    with Pool(workers, initializer=init, initargs=(hmm_path,)) as pool, \
            open(out_path, "w", newline="\n") as fh:
        fh.write("accession\tgene_call\tconstruct\tresult\tbits\tfirst\tlast\tloci\n")
        for rows in pool.imap(work, jobs, chunksize=4):
            for row in rows:
                fh.write("\t".join(str(v) for v in row) + "\n")
            done += 1
            if done % 500 == 0:
                print(f"  {done} of {len(jobs)}", file=sys.stderr, flush=True)
    print(f"planted in {done} genomes, draw {draw}")


if __name__ == "__main__":
    main()
