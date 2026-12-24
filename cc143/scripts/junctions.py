"""Line up the kept RNA reads with the target regions and find reads that jump.

Every read is laid on the RNA-sense strand of a target region as a chain of
exactly matching stretches ("segments"). A read from a plain, linear RNA is
one segment. A read that runs from the end of an RNA back into its start has
two segments, the second one lying upstream of the first on the genome: a
"back-jump". A read that goes around a circle more than once has three.

No junction is assumed in advance: jumps are read off the reads.

Writes OUT_PREFIX.reads.tsv.gz, one row per read that lines up with a region
over at least 25 letters, and OUT_PREFIX.regions.tsv with the regions used.

Usage:
    python -I junctions.py KEPT.fastq.gz TARGETS.tsv DATA_DIR OUT_PREFIX [WORKERS]
"""
import csv
import glob
import gzip
import sys
from multiprocessing import Pool
from pathlib import Path

SEED = 12          # letters of an exact match needed to start a segment
LOOKAHEAD = 8      # a mismatch is read through if this many letters match after it
MAX_SKIP = 12      # letters that may be skipped to find the next segment
MIN_ALIGNED = 25   # reads with fewer matching letters are left out (chance matches)
ADAPTER = "AGATCGGAAGAGC"   # start of the Illumina adapter, read when the insert is short
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def build_index(ref, k=SEED):
    index = {}
    for i in range(len(ref) - k + 1):
        index.setdefault(ref[i:i + k], []).append(i)
    return index


def extend(read, i, ref, j, lookahead=LOOKAHEAD):
    """Length of the match of read[i:] against ref[j:], and the mismatches
    read through. A mismatch ends the match unless the next `lookahead`
    letters all match (a lone sequencing error)."""
    n = mm = 0
    limit = min(len(read) - i, len(ref) - j)
    while n < limit:
        if read[i + n] == ref[j + n]:
            n += 1
            continue
        a = read[i + n + 1:i + n + 1 + lookahead]
        if len(a) == lookahead and a == ref[j + n + 1:j + n + 1 + lookahead]:
            mm += 1
            n += 1 + lookahead
            continue
        break
    return n, mm


def decompose(read, ref, index, k=SEED):
    """Chain of segments (read_start, read_end, ref_start, mismatches) that
    covers the read from left to right. Each segment starts with an exact
    match of k letters and is extended as far as it goes; the next segment
    starts where the last one ended, or up to MAX_SKIP letters later (a
    sequencing error next to a junction); such a hole is then closed by
    close_gaps()."""
    segs, pos, n = [], 0, len(read)
    while pos <= n - k:
        best = None
        for j in index.get(read[pos:pos + k], ()):
            length, mm = extend(read, pos, ref, j)
            # prefer the longest; on a tie the one that continues the last segment
            key = (length, -abs((j - pos) - (segs[-1][2] - segs[-1][0])) if segs else 0)
            if best is None or key > best[0]:
                best = (key, length, mm, j)
        if best is None:
            if segs and pos - segs[-1][1] >= MAX_SKIP:
                break
            pos += 1
            continue
        _, length, mm, j = best
        if segs and (j - pos) == (segs[-1][2] - segs[-1][0]):
            r0, _, j0, mm0 = segs[-1]          # same diagonal: one segment with errors
            segs[-1] = (r0, pos + length, j0, mm0 + mm + 1)
        else:
            segs.append((pos, pos + length, j, mm))
        pos += length
    return close_gaps(read, ref, segs)


def close_gaps(read, ref, segs, max_mm=2):
    """Where two neighbouring segments leave a few read letters between them,
    give those letters to the two segments at the split with the fewest
    mismatches. A hole that needs more than `max_mm` mismatches stays."""
    out = list(segs)
    for i in range(len(out) - 1):
        r0, r1, j0, mm0 = out[i]
        s0, s1, k0, mm1 = out[i + 1]
        if s0 <= r1:
            continue
        d1, d2 = j0 - r0, k0 - s0
        best = None
        for t in range(r1, s0 + 1):
            if t + d1 > len(ref) or r1 + d2 < 0:
                continue
            mm = sum(1 for x in range(r1, t) if read[x] != ref[x + d1]) \
                + sum(1 for x in range(t, s0) if read[x] != ref[x + d2])
            if best is None or mm < best[0]:
                best = (mm, t)
        if best is not None and best[0] <= max_mm:
            mm, t = best
            out[i] = (r0, t, j0, mm0 + mm)
            out[i + 1] = (t, s1, k0 - (s0 - t), mm1)
    return out


def jumps(read, ref, segs):
    """For each pair of neighbouring segments: (donor, acceptor, slack).
    donor = ref index just after the first segment; acceptor = ref index where
    the second starts; both moved left as far as the letters allow, so a
    junction has one name whatever letters the two sides share. slack = how
    many positions the junction could sit further right. Segments that do not
    touch in the read (letters skipped between them) give None."""
    out = []
    for (r0, r1, j0, _), (s0, s1, k0, _) in zip(segs, segs[1:]):
        if s0 != r1:
            out.append(None)
            continue
        donor, acceptor = j0 + (r1 - r0), k0
        left = 0
        while (acceptor - 1 - left >= 0 and r1 - 1 - left >= r0
               and ref[acceptor - 1 - left] == read[r1 - 1 - left]):
            left += 1
        out.append((donor - left, acceptor - left, left))
    return out


def adapter_tail(tail):
    """True if the unaligned end of a read looks like the adapter. The first
    one or two adapter letters may be missing from the tail: they are laid
    on the reference when they happen to equal its next letters."""
    for skip in (0, 1, 2):
        adapter = ADAPTER[skip:]
        n = min(len(tail), len(adapter))
        if n >= 4 and sum(1 for a, b in zip(tail[:n], adapter[:n]) if a == b) >= n - 1:
            return True
    return False


def lay(read, ref, index):
    """Best lay of a read as sequenced: tries the read and its reverse
    complement. Returns (orientation, segments, oriented read) or None.
    orientation '+' means the read as sequenced is in the RNA's sense."""
    best = None
    for orient, seq in (("+", read), ("-", revcomp(read))):
        segs = decompose(seq, ref, index)
        covered = sum(r1 - r0 for r0, r1, _, _ in segs)
        if segs and (best is None or covered > best[0]):
            best = (covered, orient, segs, seq)
    if best is None:
        return None
    return best[1], best[2], best[3]


# ------------------------------------------------------------------ regions

def load_regions(targets_path, data_dir):
    """Target regions, overlapping ones of a genome merged, each as the RNA's
    sense strand. Returns a list of dicts with name, ref, genes: [(name,
    start, end)] in ref coordinates."""
    rows = []
    with open(targets_path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for key in ("region_start", "region_end", "gene_start", "gene_end"):
                r[key] = int(r[key])
            rows.append(r)
    genomes = {}
    regions = []
    for r in rows:
        acc = r["accession"]
        if acc not in genomes:
            path = glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.fna.gz"))[0]
            name, parts, contigs = None, [], {}
            with gzip.open(path, "rt") as gh:
                for line in gh:
                    if line.startswith(">"):
                        if name:
                            contigs[name] = "".join(parts)
                        name, parts = line[1:].split()[0], []
                    else:
                        parts.append(line.strip().upper())
            contigs[name] = "".join(parts)
            genomes[acc] = contigs
        last = regions[-1] if regions else None
        if (last and last["accession"] == acc and last["contig"] == r["contig"]
                and last["strand"] == r["strand"] and r["region_start"] < last["end"]):
            last["end"] = max(last["end"], r["region_end"])
            last["rows"].append(r)
        else:
            regions.append({"accession": acc, "contig": r["contig"], "strand": r["strand"],
                            "start": r["region_start"], "end": r["region_end"], "rows": [r]})
    out = []
    for reg in regions:
        seq = genomes[reg["accession"]][reg["contig"]][reg["start"]:reg["end"]]
        genes = []
        for r in reg["rows"]:
            if reg["strand"] == "+":
                genes.append((r["name"], r["gene_start"] - reg["start"], r["gene_end"] - reg["start"]))
            else:
                genes.append((r["name"], reg["end"] - r["gene_end"], reg["end"] - r["gene_start"]))
        name = reg["rows"][0]["name"] if len(reg["rows"]) == 1 else \
            reg["rows"][0]["name"].rsplit("_", 1)[0]
        out.append({"name": name, "kind": reg["rows"][0]["kind"],
                    "ref": seq if reg["strand"] == "+" else revcomp(seq),
                    "genes": sorted(genes, key=lambda g: g[1]),
                    "accession": reg["accession"], "contig": reg["contig"],
                    "strand": reg["strand"], "start": reg["start"], "end": reg["end"]})
    return out


def votes(seq, index, k=SEED):
    """How many of the read's k-letter words (every k-th one) occur in a region."""
    return sum(1 for i in range(0, len(seq) - k + 1, k // 2) if seq[i:i + k] in index)


def best_region(read, regions, indexes):
    """The region a read lays on best, as (covered, region, (orientation,
    segments, oriented read)). None if it lays on none. Only the regions and
    orientations that share the most 12-letter words with the read are tried
    in full."""
    rc = revcomp(read)
    cand = []
    for n, index in enumerate(indexes):
        for orient, seq in (("+", read), ("-", rc)):
            v = votes(seq, index)
            if v:
                cand.append((v, n, orient, seq))
    if not cand:
        return None
    top = max(c[0] for c in cand)
    best = None
    for v, n, orient, seq in cand:
        if v < top - 1:
            continue
        segs = decompose(seq, regions[n]["ref"], indexes[n])
        covered = sum(r1 - r0 for r0, r1, _, _ in segs)
        if segs and (best is None or covered > best[0]):
            best = (covered, regions[n], (orient, segs, seq))
    return best


def fastq_pairs(path):
    """(pair number, [read 1, read 2]) from the kept-reads file."""
    with gzip.open(path, "rt") as fh:
        while True:
            h1 = fh.readline()
            if not h1:
                return
            s1 = fh.readline().strip()
            fh.readline(); fh.readline()
            fh.readline()
            s2 = fh.readline().strip()
            fh.readline(); fh.readline()
            yield int(h1[1:].split()[0]), [s1, s2]


_regions = _indexes = None


def init(targets, data_dir):
    global _regions, _indexes
    _regions = load_regions(targets, data_dir)
    _indexes = [build_index(r["ref"]) for r in _regions]


def rows_for(chunk):
    out = []
    for pair, reads in chunk:
        for mate, read in enumerate(reads, 1):
            got = best_region(read, _regions, _indexes)
            if got is None:
                continue
            covered, reg, (orient, segs, seq) = got
            if covered < MIN_ALIGNED:
                continue
            js = jumps(seq, reg["ref"], segs)
            tail = seq[segs[-1][1]:]
            out.append("\t".join([
                str(pair), str(mate), reg["name"], orient, str(len(read)),
                ";".join(f"{r0}-{r1}@{j}/{mm}" for r0, r1, j, mm in segs),
                ";".join("skip" if j is None else f"{j[0]}>{j[1]}~{j[2]}" for j in js),
                str(covered), str(len(tail)), "1" if adapter_tail(tail) else "0"]))
    return len(chunk) * 2, out


def chunks_of(pairs, size=2000):
    chunk = []
    for item in pairs:
        chunk.append(item)
        if len(chunk) == size:
            yield chunk
            chunk = []
    if chunk:
        yield chunk


def main():
    kept, targets, data_dir, prefix = sys.argv[1:5]
    workers = min(int(sys.argv[5]), 6) if len(sys.argv) > 5 else 4
    regions = load_regions(targets, data_dir)
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    with open(prefix + ".regions.tsv", "w", newline="\n") as fh:
        fh.write("region\tkind\taccession\tcontig\tstrand\tstart\tend\tgenes\tref\n")
        for r in regions:
            genes = ";".join(f"{n}:{a}-{b}" for n, a, b in r["genes"])
            fh.write(f"{r['name']}\t{r['kind']}\t{r['accession']}\t{r['contig']}\t{r['strand']}"
                     f"\t{r['start']}\t{r['end']}\t{genes}\t{r['ref']}\n")
    n = laid = 0
    with Pool(workers, initializer=init, initargs=(targets, data_dir)) as pool, \
            gzip.open(prefix + ".reads.tsv.gz", "wt", newline="\n", compresslevel=4) as out:
        out.write("pair\tmate\tregion\torientation\tread_len\tsegments\tjumps\taligned\ttail\ttail_adapter\n")
        for count, rows in pool.imap(rows_for, chunks_of(fastq_pairs(kept)), chunksize=1):
            n += count
            laid += len(rows)
            if rows:
                out.write("\n".join(rows) + "\n")
    print(f"{n} reads, {laid} laid on a region")


if __name__ == "__main__":
    main()
