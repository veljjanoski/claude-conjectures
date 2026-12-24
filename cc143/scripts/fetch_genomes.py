"""Download genome sequences (and, on request, annotations) from NCBI.

For every accession in column `accession` of LIST.tsv, fetches
    <accession>_<name>_genomic.fna.gz
(and <accession>_<name>_genomic.gff.gz when the row's `gff` column is "1")
from NCBI's assembly folder into DATA_DIR/genomes/<accession>/ and checks each
file against NCBI's md5checksums.txt. Resumable: verified files are skipped.

Writes LOG.tsv (accession, status, folder, md5 of the sequence file).
Accessions not in LIST.tsv keep their old lines in the log.

Usage:
    python -I fetch_genomes.py LIST.tsv DATA_DIR LOG.tsv [WORKERS]
"""
import csv
import hashlib
import re
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
WORKERS = 6   # stay polite to NCBI
RETRIES = 3


def get(url, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    return urllib.request.urlopen(req, timeout=timeout)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fetch_once(acc, want_gff, data_dir):
    digits = acc.split("_")[1].split(".")[0]
    parent = f"{BASE}/{acc[:3]}/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}"
    out = data_dir / "genomes" / acc
    sums_path = out / "md5checksums.txt"
    folder_path = out / "folder.txt"
    if sums_path.exists() and folder_path.exists():
        folder, sums = folder_path.read_text().strip(), sums_path.read_text()
    else:
        listing = get(parent + "/").read().decode()
        m = re.search(r'href="(%s_[^/"]+)/"' % re.escape(acc), listing)
        if not m:
            return acc, "no-folder", "", ""
        folder = m.group(1)
        sums = get(f"{parent}/{folder}/md5checksums.txt").read().decode()
        out.mkdir(parents=True, exist_ok=True)
        sums_path.write_text(sums)
        folder_path.write_text(folder)
    digest, cached = "", True
    suffixes = ["_genomic.fna.gz"] + (["_genomic.gff.gz"] if want_gff else [])
    for suffix in suffixes:
        fname = folder + suffix
        want = next((ln.split()[0] for ln in sums.splitlines() if ln.endswith("/" + fname)), None)
        if want is None:
            if suffix.endswith("gff.gz"):
                continue          # GenBank-only assemblies may have no annotation
            return acc, "no-md5:" + suffix, folder, ""
        dest = out / fname
        if not (dest.exists() and md5(dest) == want):
            cached = False
            tmp = dest.with_suffix(".part")
            with get(f"{parent}/{folder}/{fname}", timeout=600) as r, open(tmp, "wb") as fh:
                for block in iter(lambda: r.read(1 << 20), b""):
                    fh.write(block)
            if md5(tmp) != want:
                tmp.unlink()
                return acc, "md5-mismatch:" + suffix, folder, ""
            tmp.replace(dest)
        if suffix.endswith("fna.gz"):
            digest = want
    return acc, "ok-cached" if cached else "ok", folder, digest


def fetch(job, data_dir):
    acc, want_gff = job
    err = ""
    for attempt in range(RETRIES):
        try:
            return fetch_once(acc, want_gff, data_dir)
        except Exception as e:  # network errors: retry, then report; rerun to retry again
            err = f"error:{type(e).__name__}:{e}"
            time.sleep(2 + 3 * attempt)
    return acc, err, "", ""


def main():
    listing, data_dir, log = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    jobs = {}
    with open(listing, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc = row["accession"]
            jobs[acc] = jobs.get(acc, False) or row.get("gff", "") == "1"
    jobs = sorted(jobs.items())
    workers = min(int(sys.argv[4]), WORKERS) if len(sys.argv) > 4 else WORKERS
    old = {}
    if log.exists():
        for ln in log.read_text().splitlines()[1:]:
            old[ln.split("\t")[0]] = ln
    done = 0
    with ThreadPoolExecutor(workers) as ex:
        for acc, status, folder, digest in ex.map(lambda j: fetch(j, data_dir), jobs):
            old[acc] = "\t".join([acc, "ok" if status.startswith("ok") else status, folder, digest])
            done += 1
            if done % 500 == 0:
                print(f"  {done} of {len(jobs)}", file=sys.stderr, flush=True)
    with open(log, "w", newline="\n") as fh:
        fh.write("accession\tstatus\tfolder\tmd5_fna\n")
        for acc in sorted(old):
            fh.write(old[acc] + "\n")
    bad = [a for a, _ in jobs if old[a].split("\t")[1] != "ok"]
    print(f"done: {len(jobs) - len(bad)} of {len(jobs)} verified")
    for a in bad:
        print("  FAILED", old[a])


if __name__ == "__main__":
    main()
