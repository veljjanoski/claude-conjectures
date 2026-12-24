"""Read an RNA-seq run from the European Nucleotide Archive as a stream and keep
only the read pairs that match the target regions.

Nothing but the kept pairs is written to disk. The two files of a paired run
(_1 and _2) are read side by side. A pair is kept if either read shares a
stretch of K letters with a target region or its reverse complement; reads are
tested at every STEP-th position, so any exact match of K+STEP-1 = 29 letters
is found. The md5 of each compressed file is computed on the way and compared
with the archive's. Every record is checked as it is read; if the data arrive
damaged, the stream goes back to the last saved point (every million pairs)
and asks for the bytes again.

Writes OUT_DIR/RUN.kept.fastq.gz (the two reads of a pair one after the other;
the header starts with the pair's number in the run, counted from 0) and
OUT_DIR/RUN.filter.json.

Usage:
    python -I stream_filter.py RUN RUNS.tsv TARGETS.tsv DATA_DIR OUT_DIR [MAX_PAIRS]
"""
import csv
import glob
import gzip
import hashlib
import json
import sys
import time
import urllib.request
import zlib
from pathlib import Path

K = 20
STEP = 10
COMP = bytes.maketrans(b"ACGT", b"TGCA")


def revcomp(b):
    return b.translate(COMP)[::-1]


def kmer_set(regions, k=K):
    """All stretches of k letters of the regions and their reverse complements."""
    out = set()
    for seq in regions:
        for s in (seq, revcomp(seq)):
            for i in range(len(s) - k + 1):
                out.add(s[i:i + k])
    return out


def matches(read, kmers, k=K, step=STEP):
    for j in range(0, len(read) - k + 1, step):
        if read[j:j + k] in kmers:
            return True
    return False


def open_url(url, offset):
    headers = {"User-Agent": "python-urllib"}
    if offset:
        headers["Range"] = f"bytes={offset}-"
    resp = urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=120)
    if offset and (resp.status != 206 or not
                   (resp.headers.get("Content-Range") or "").startswith(f"bytes {offset}-")):
        raise OSError("server did not resume at the byte asked for")
    return resp


class Corrupt(Exception):
    """The data read are not FASTQ records of this run (damaged in transit)."""


class Stream:
    """Compressed bytes of one file, with resume after a dropped connection."""

    def __init__(self, url, size, opener=open_url, wait=5.0, max_tries=30):
        self.url, self.size, self.opener = url, size, opener
        self.wait, self.max_tries = wait, max_tries
        self.offset, self.md5, self.resumed, self.resp = 0, hashlib.md5(), 0, None

    def drop(self):
        """Forget the open connection; the next read asks again from `offset`."""
        if self.resp is not None:
            try:
                self.resp.close()
            except Exception:
                pass
        self.resp = None

    def next_chunk(self, block=1 << 20):
        """The next bytes of the file, or None at its end."""
        tries = 0
        while self.offset < self.size:
            try:
                if self.resp is None:
                    self.resp = self.opener(self.url, self.offset)
                data = self.resp.read(block)
                if not data:
                    raise OSError("connection ended early")
            except Exception as e:  # network trouble: wait and resume where we were
                self.drop()
                tries += 1
                self.resumed += 1
                if tries > self.max_tries:
                    raise OSError(f"gave up at byte {self.offset}: {e}") from e
                time.sleep(min(60.0, self.wait * tries))
                continue
            self.offset += len(data)
            self.md5.update(data)
            return data
        return None

    def chunks(self, block=1 << 20):
        while True:
            data = self.next_chunk(block)
            if data is None:
                return
            yield data


class Reader:
    """The lines of one gzipped FASTQ file (one or more gzip members), read
    chunk by chunk. `snapshot` and `restore` let the caller go back to an
    earlier point of the file after damaged data."""

    def __init__(self, stream, block=1 << 20):
        self.stream, self.block = stream, block
        self.d, self.tail, self.lines, self.done = zlib.decompressobj(31), b"", [], False

    def more(self):
        """Read one more chunk and add its complete lines to `lines`."""
        chunk = self.stream.next_chunk(self.block)
        if chunk is None:
            self.done = True
            if self.tail:
                self.lines.append(self.tail)
                self.tail = b""
            return
        while chunk:
            out = self.d.decompress(chunk)
            if self.d.eof:
                chunk, self.d = self.d.unused_data, zlib.decompressobj(31)
            else:
                chunk = b""
            if out:
                parts = (self.tail + out).split(b"\n")
                self.tail = parts.pop()
                self.lines.extend(parts)

    def snapshot(self):
        return (self.stream.offset, self.stream.md5.copy(), self.d.copy(), self.tail,
                list(self.lines), self.done)

    def restore(self, snap):
        offset, md5, d, self.tail, lines, self.done = snap
        self.stream.offset, self.stream.md5 = offset, md5.copy()
        self.d, self.lines = d.copy(), list(lines)
        self.stream.drop()


def read_id(header):
    """Read name without the /1 or /2 mark."""
    name = header.split()[0]
    return name[:-2] if name.endswith((b"/1", b"/2")) else name


def filter_run(readers, kmers, out, prefix=b"@", max_pairs=None, progress=None,
               every=1000000, tries_per_point=2, log=None):
    """Read the two files side by side and write the matching pairs to `out`
    (a seekable binary file; one gzip member per `every` pairs read).

    Every record is checked: the header must start with `prefix`, the third
    line with "+", sequence and quality must have the same length, and (for
    every 64th pair) the two reads must carry the same name. Data damaged in
    transit fail these checks or cannot be decompressed; the function then
    goes back to the last saved point, asks the archive for the bytes again
    and carries on. If that fails `tries_per_point` times it goes back one
    saved point further (three are remembered), cutting `out` back to that
    point. Nothing is written to `out` between two saved points. Returns
    (pairs read, pairs kept, number of such returns)."""
    r1, r2 = readers
    state = {"total": 0, "kept": 0}
    buf, history, rollbacks, in_a_row = [], [], 0, 0

    def well_formed(lines, i):
        return (lines[i].startswith(prefix) and lines[i + 2][:1] == b"+"
                and len(lines[i + 1]) == len(lines[i + 3]))

    def save():
        # lines read ahead in one file must be sound too before the point is kept
        for r in (r1, r2):
            for i in range(0, len(r.lines) - len(r.lines) % 4, 4):
                if not well_formed(r.lines, i):
                    raise Corrupt(f"pair near {state['total']}: {r.lines[i][:70]!r}")
        if buf:
            out.write(gzip.compress(b"".join(buf), 3))
            buf.clear()
        history.append((r1.snapshot(), r2.snapshot(), state["total"], state["kept"], out.tell()))
        del history[:-3]

    save()
    next_save = every
    while True:
        try:
            while len(r1.lines) < 4 and not r1.done:
                r1.more()
            while len(r2.lines) < 4 and not r2.done:
                r2.more()
            n = min(len(r1.lines), len(r2.lines)) // 4 * 4
            if n == 0:
                if r1.lines or r2.lines:
                    raise ValueError("the two files do not hold the same number of reads")
                save()
                break
            l1, l2 = r1.lines, r2.lines
            stop = False
            for i in range(0, n, 4):
                total = state["total"]
                h1, s1, h2, s2 = l1[i], l1[i + 1], l2[i], l2[i + 1]
                if not (well_formed(l1, i) and well_formed(l2, i)) \
                        or (total % 64 == 0 and read_id(h1) != read_id(h2)):
                    raise Corrupt(f"pair {total}: {h1[:70]!r} {h2[:70]!r}")
                if matches(s1, kmers) or matches(s2, kmers):
                    tag = b"@%d " % total
                    buf.append(tag + h1[1:] + b"\n" + s1 + b"\n+\n" + l1[i + 3] + b"\n"
                               + tag + h2[1:] + b"\n" + s2 + b"\n+\n" + l2[i + 3] + b"\n")
                    state["kept"] += 1
                state["total"] = total + 1
                if progress and state["total"] % 5000000 == 0:
                    progress(state["total"], state["kept"])
                if max_pairs and state["total"] >= max_pairs:
                    stop = True
                    break
            if stop:
                if buf:
                    out.write(gzip.compress(b"".join(buf), 3))
                break
            del l1[:n]
            del l2[:n]
            if state["total"] >= next_save:
                save()
                next_save = state["total"] - state["total"] % every + every
                in_a_row = 0
        except (Corrupt, zlib.error) as e:
            rollbacks += 1
            in_a_row += 1
            if in_a_row > tries_per_point:
                if len(history) == 1:
                    raise
                history.pop()
                in_a_row = 1
            snap1, snap2, total, kept, out_pos = history[-1]
            if log:
                log(f"damaged data ({e}); going back to pair {total}")
            r1.restore(snap1)
            r2.restore(snap2)
            state["total"], state["kept"] = total, kept
            buf.clear()
            out.seek(out_pos)
            out.truncate()
            next_save = total - total % every + every
    return state["total"], state["kept"], rollbacks


def target_regions(targets_path, data_dir):
    seqs = {}
    regions = []
    with open(targets_path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = r["accession"]
            if acc not in seqs:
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
                seqs[acc] = contigs
            regions.append(seqs[acc][r["contig"]][int(r["region_start"]):int(r["region_end"])].encode())
    return regions


def main():
    run, runs_path, targets_path, data_dir, out_dir = sys.argv[1:6]
    max_pairs = int(sys.argv[6]) if len(sys.argv) > 6 else None
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(runs_path, newline="") as fh:
        files = sorted((r for r in csv.DictReader(fh, delimiter="\t") if r["run"] == run),
                       key=lambda r: r["file"])
    if len(files) != 2:
        raise SystemExit(f"expected two files for {run}")
    kmers = kmer_set(target_regions(targets_path, data_dir))
    streams = [Stream(f["url"], int(f["bytes"])) for f in files]
    started = time.time()

    def progress(total, kept):
        done = streams[0].offset / streams[0].size
        print(f"  {run}: {total} pairs, {kept} kept, {done:.1%} of the file, "
              f"{(time.time() - started) / 60:.0f} min", file=sys.stderr, flush=True)

    def log(text):
        print(f"  {run}: {text}", file=sys.stderr, flush=True)

    tmp = out_dir / f"{run}.kept.fastq.gz.part"
    with open(tmp, "wb") as out:
        total, kept, rollbacks = filter_run(
            [Reader(s) for s in streams], kmers, out, b"@" + run.encode() + b".",
            max_pairs, progress, log=log)
    complete = max_pairs is None
    md5_ok = [s.md5.hexdigest() == f["md5"] for s, f in zip(streams, files)] if complete else None
    stats = {"run": run, "pairs_read": total, "pairs_kept": kept, "complete_run": complete,
             "pairs_expected": int(files[0]["read_pairs"]),
             "md5_matches_archive": md5_ok, "reconnects": [s.resumed for s in streams],
             "returns_after_damaged_data": rollbacks,
             "k": K, "step": STEP, "target_kmers": len(kmers),
             "minutes": round((time.time() - started) / 60, 1)}
    name = f"{run}.kept.fastq.gz" if complete else f"{run}.first{max_pairs}.kept.fastq.gz"
    print(json.dumps(stats))
    if complete and (not all(md5_ok) or total != stats["pairs_expected"]):
        # the kept reads stay under the .part name and no .filter.json is written
        raise SystemExit("checksum or read count does not match the archive")
    tmp.replace(out_dir / name)
    with open(out_dir / name.replace(".kept.fastq.gz", ".filter.json"), "w", newline="\n") as fh:
        json.dump(stats, fh, indent=1)


if __name__ == "__main__":
    main()
