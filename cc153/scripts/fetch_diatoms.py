"""Download every public diatom (Bacillariophyta, NCBI taxid 2836) GenBank assembly.

Reads the NCBI Datasets report saved by:
    curl "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/2836/dataset_report?page_size=1000"
and fetches <accession>_<name>_genomic.fna.gz for each GCA accession into
DATA_DIR/<accession>/, verifying NCBI's md5. Resumable: verified files are skipped.

Usage:
    python -I fetch_diatoms.py REPORT.json DATA_DIR
"""
import hashlib
import json
import re
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
WORKERS = 4  # stay polite to NCBI


def get(url, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    return urllib.request.urlopen(req, timeout=timeout)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fetch(acc, data_dir):
    digits = acc.split("_")[1].split(".")[0]
    parent = f"{BASE}/{acc[:3]}/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}"
    try:
        listing = get(parent + "/").read().decode()
        m = re.search(r'href="(%s_[^/"]+)/"' % re.escape(acc), listing)
        if not m:
            return acc, "no-folder", ""
        folder = m.group(1)
        fname = f"{folder}_genomic.fna.gz"
        out = data_dir / acc
        out.mkdir(parents=True, exist_ok=True)
        sums = get(f"{parent}/{folder}/md5checksums.txt").read().decode()
        want = next((ln.split()[0] for ln in sums.splitlines() if ln.endswith("/" + fname)), None)
        if want is None:
            return acc, "no-md5", fname
        dest = out / fname
        if dest.exists() and md5(dest) == want:
            return acc, "ok-cached", fname
        tmp = dest.with_suffix(".part")
        with get(f"{parent}/{folder}/{fname}", timeout=600) as r, open(tmp, "wb") as fh:
            for block in iter(lambda: r.read(1 << 20), b""):
                fh.write(block)
        if md5(tmp) != want:
            tmp.unlink()
            return acc, "md5-mismatch", fname
        tmp.replace(dest)
        return acc, "ok", fname
    except Exception as e:  # network errors: report and carry on, rerun to retry
        return acc, f"error:{type(e).__name__}:{e}", ""


def main():
    report, data_dir = Path(sys.argv[1]), Path(sys.argv[2])
    accs = sorted(r["accession"] for r in json.load(open(report))["reports"]
                  if r["accession"].startswith("GCA_"))
    log = data_dir / "_listing" / "fetch_log.tsv"
    with ThreadPoolExecutor(WORKERS) as ex, open(log, "w") as fh:
        fh.write("accession\tstatus\tfile\n")
        for acc, status, fname in ex.map(lambda a: fetch(a, data_dir), accs):
            fh.write(f"{acc}\t{status}\t{fname}\n")
            fh.flush()
    lines = open(log).read().splitlines()[1:]
    ok = sum(1 for ln in lines if ln.split("\t")[1].startswith("ok"))
    print(f"done: {ok} of {len(lines)} verified")
    for ln in lines:
        if not ln.split("\t")[1].startswith("ok"):
            print("  FAILED", ln)


if __name__ == "__main__":
    main()
