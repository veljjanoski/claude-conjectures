"""Read sequencing runs from ENA on the fly and keep only the reads that
contain one of a list of short DNA words.

Nothing but the matching reads is written to disk. For every FASTQ file of
every run in RUNS.tsv the script downloads the gzip stream, checks its md5
against ENA's, unpacks it in memory and passes the text through GNU grep
(fixed words, `grep -F -f WORDS`), which prints each matching line together
with the line before it (the read's name).

    OUT_DIR/<run>_<n>.hits.txt     name line and sequence line of every hit
    OUT_DIR/stream_log.tsv         run, file, bytes, md5 ok, lines kept

Resumable: a file with a line in the log is skipped. A broken connection is
resumed from the byte where it stopped.

Usage:
    python -I stream_reads.py RUNS.tsv WORDS.txt OUT_DIR STREAMS

RUNS.tsv needs the columns run_accession, fastq_ftp, fastq_md5, fastq_bytes
(as ENA's file report gives them; several files are separated by ";").
"""
import csv
import hashlib
import shutil
import subprocess
import sys
import threading
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

CHUNK = 1 << 20
LOCK = threading.Lock()


def open_from(url, start):
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib",
                                               "Range": f"bytes={start}-"})
    return urllib.request.urlopen(req, timeout=120)


def scan_file(run, url, want_md5, want_bytes, words, out_dir):
    """Stream one FASTQ file through grep. Returns (bytes read, md5 ok, lines kept)."""
    name = url.rsplit("/", 1)[1].replace(".fastq.gz", "")
    dest = out_dir / f"{name}.hits.txt"
    tmp = out_dir / f"{name}.hits.part"
    grep = shutil.which("grep")
    if grep is None:
        raise RuntimeError("GNU grep not found on PATH")
    with open(tmp, "wb") as out:
        proc = subprocess.Popen([grep, "-B1", "--no-group-separator", "-F", "-f", str(words)],
                                stdin=subprocess.PIPE, stdout=out)
        md5 = hashlib.md5()
        unzip = zlib.decompressobj(31)
        pos, failures = 0, 0
        while pos < want_bytes:
            try:
                with open_from(url, pos) as r:
                    while True:
                        block = r.read(CHUNK)
                        if not block:
                            break
                        md5.update(block)
                        pos += len(block)
                        data = block
                        while data:                      # a .gz file may hold several members
                            proc.stdin.write(unzip.decompress(data))
                            if unzip.eof:
                                data = unzip.unused_data
                                unzip = zlib.decompressobj(31)
                            else:
                                data = b""
                failures = 0
            except Exception as e:                       # network trouble: resume from pos
                failures += 1
                if failures > 30:
                    proc.stdin.close()
                    proc.wait()
                    raise RuntimeError(f"{name}: gave up at byte {pos}: {e}")
                time.sleep(min(300, 10 * failures))
        proc.stdin.close()
        if proc.wait() not in (0, 1):                    # grep: 1 means no line matched
            raise RuntimeError(f"{name}: grep failed")
    ok = md5.hexdigest() == want_md5
    if ok:
        tmp.replace(dest)
    with open(dest if ok else tmp, "rb") as fh:
        kept = sum(1 for _ in fh)
    return pos, ok, kept


def main():
    runs_path, words, out_dir, streams = sys.argv[1:5]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "stream_log.tsv"
    done = set()
    if log_path.exists():
        for line in log_path.read_text().splitlines()[1:]:
            p = line.split("\t")
            if p[3] == "1":
                done.add(p[1])
    else:
        log_path.write_text("run\tfile\tbytes\tmd5_ok\tlines_kept\n")
    jobs = []
    with open(runs_path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            urls = [u for u in r["fastq_ftp"].split(";") if u]
            md5s = r["fastq_md5"].split(";")
            sizes = r["fastq_bytes"].split(";")
            for u, m, b in zip(urls, md5s, sizes):
                fname = u.rsplit("/", 1)[1]
                if fname not in done:
                    jobs.append((r["run_accession"], "https://" + u, m, int(b), fname))
    print(f"{len(jobs)} files to read, {sum(j[3] for j in jobs) / 1e9:.1f} GB", flush=True)

    def work(job):
        run, url, m, b, fname = job
        try:
            n, ok, kept = scan_file(run, url, m, b, words, out_dir)
        except Exception as e:
            print(f"  FAILED {fname}: {e}", flush=True)
            return
        with LOCK:
            with open(log_path, "a", newline="\n") as fh:
                fh.write(f"{run}\t{fname}\t{n}\t{int(ok)}\t{kept}\n")
            print(f"  {fname}: {n / 1e9:.2f} GB, md5 {'ok' if ok else 'MISMATCH'}, {kept} lines", flush=True)

    with ThreadPoolExecutor(int(streams)) as ex:
        list(ex.map(work, jobs))
    print("done")


if __name__ == "__main__":
    main()
