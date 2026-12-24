"""Pull, from the public Logan assemblies of sequencing runs, the contigs that
contain one of a list of short DNA words.

Logan (https://github.com/IndexThePlanet/Logan) holds an assembly of every
public run of the Sequence Read Archive. For each run of RUNS.tsv this
script streams `<run>.contigs.fa.zst` from Logan's public bucket, unpacks it
in memory and passes it through GNU grep (fixed words), which keeps each
matching sequence line with the name line before it. The kept contigs of a
run are written as if they were a small genome:

    OUT_DIR/genomes/LOGAN_<run>/LOGAN_<run>_genomic.fna.gz
    OUT_DIR/logan_set.tsv      accession (LOGAN_<run>), run, study, role
    OUT_DIR/logan_log.tsv      run, bytes read, bytes expected, contigs kept

so that the other scripts (scan_genomes.py, call_loci.py, boundaries.py,
alleles.py) can be run on them unchanged. Logan gives no checksum; the
number of bytes read is compared with the size the server reports.

Usage:
    python -I logan_contigs.py RUNS.tsv WORDS.txt OUT_DIR STREAMS
"""
import csv
import gzip
import shutil
import subprocess
import sys
import threading
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import zstandard

URL = "https://s3.amazonaws.com/logan-pub/c/{run}/{run}.contigs.fa.zst"
CHUNK = 1 << 20
LOCK = threading.Lock()


class Counted:
    """Wraps a response and counts the bytes read from it."""

    def __init__(self, raw):
        self.raw, self.n = raw, 0

    def read(self, size=-1):
        data = self.raw.read(size)
        self.n += len(data)
        return data


def fetch(run, words, out_dir):
    url = URL.format(run=run)
    grep = shutil.which("grep")
    if grep is None:
        raise RuntimeError("GNU grep not found on PATH")
    tmp = out_dir / f"{run}.part"
    for attempt in range(1, 6):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
            with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as out:
                expected = int(r.headers.get("Content-Length", "0"))
                proc = subprocess.Popen([grep, "-B1", "--no-group-separator", "-F", "-f", str(words)],
                                        stdin=subprocess.PIPE, stdout=out)
                counted = Counted(r)
                # a Logan file is several zstd frames one after another
                reader = zstandard.ZstdDecompressor().stream_reader(counted, read_across_frames=True)
                while True:
                    block = reader.read(CHUNK)
                    if not block:
                        break
                    proc.stdin.write(block)
                got = counted.n
                proc.stdin.close()
                if proc.wait() not in (0, 1):
                    raise RuntimeError("grep failed")
            if expected and got != expected:
                raise RuntimeError(f"read {got} of {expected} bytes")
            break
        except Exception as e:
            if attempt == 5:
                raise RuntimeError(f"{run}: {e}")
            time.sleep(20 * attempt)
    acc = f"LOGAN_{run}"
    dest = out_dir / "genomes" / acc
    dest.mkdir(parents=True, exist_ok=True)
    kept = 0
    with open(tmp, encoding="ascii", errors="replace") as fh, \
            gzip.open(dest / f"{acc}_genomic.fna.gz", "wt", newline="\n") as out:
        name = None
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
            elif name and line:
                out.write(f">{name}\n{line.upper()}\n")
                kept += 1
                name = None
    tmp.unlink()
    return got, expected, kept


def main():
    runs_path, words, out_dir, streams = sys.argv[1:5]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "logan_log.tsv"
    done = set()
    if log_path.exists():
        done = {line.split("\t")[0] for line in log_path.read_text().splitlines()[1:]}
    else:
        log_path.write_text("run\tbytes_read\tbytes_expected\tcontigs_kept\n")
    with open(runs_path, newline="", encoding="utf-8") as fh:
        runs = list(csv.DictReader(fh, delimiter="\t"))
    with open(out_dir / "logan_set.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\trun\tstudy\trole\tpage_named\n")
        for r in runs:
            fh.write(f"LOGAN_{r['run_accession']}\t{r['run_accession']}\t"
                     f"{r.get('secondary_study_accession', '')}\tlogan\t0\n")

    def work(r):
        run = r["run_accession"]
        if run in done:
            return
        try:
            got, expected, kept = fetch(run, words, out_dir)
        except Exception as e:
            print(f"  FAILED {e}", flush=True)
            return
        with LOCK:
            with open(log_path, "a", newline="\n") as fh:
                fh.write(f"{run}\t{got}\t{expected}\t{kept}\n")
            print(f"  {run}: {got / 1e6:.0f} MB, {kept} contigs kept", flush=True)

    with ThreadPoolExecutor(int(streams)) as ex:
        list(ex.map(work, runs))
    print("done")


if __name__ == "__main__":
    main()
