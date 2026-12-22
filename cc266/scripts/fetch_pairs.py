"""Download the annotation (GFF) and protein files for the genomes in a pair list.

For every accession in columns acc_a / acc_b of PAIRS.tsv, fetches
    <accession>_<name>_genomic.gff.gz   and   <accession>_<name>_protein.faa.gz
from NCBI's assembly folder into DATA_DIR/genomes/<accession>/ and checks each
file against NCBI's md5checksums.txt. Resumable: verified files are skipped.
No genome sequence is downloaded; the analysis needs gene coordinates and
protein sequences only.

Writes LOG.tsv (accession, status, folder, md5 of each file). Accessions that
were not listed in PAIRS.tsv keep their old lines in the log.

Usage:
    python -I fetch_pairs.py PAIRS.tsv DATA_DIR LOG.tsv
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
SUFFIXES = ("_genomic.gff.gz", "_protein.faa.gz")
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


def fetch_once(acc, data_dir):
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
            return acc, "no-folder", "", []
        folder = m.group(1)
        sums = get(f"{parent}/{folder}/md5checksums.txt").read().decode()
        out.mkdir(parents=True, exist_ok=True)
        sums_path.write_text(sums)
        folder_path.write_text(folder)
    digests, cached = [], True
    for suffix in SUFFIXES:
        fname = folder + suffix
        want = next((ln.split()[0] for ln in sums.splitlines() if ln.endswith("/" + fname)), None)
        if want is None:
            return acc, "no-md5:" + suffix, folder, []
        dest = out / fname
        if not (dest.exists() and md5(dest) == want):
            cached = False
            tmp = dest.with_suffix(".part")
            with get(f"{parent}/{folder}/{fname}", timeout=600) as r, open(tmp, "wb") as fh:
                for block in iter(lambda: r.read(1 << 20), b""):
                    fh.write(block)
            if md5(tmp) != want:
                tmp.unlink()
                return acc, "md5-mismatch:" + suffix, folder, []
            tmp.replace(dest)
        digests.append(want)
    return acc, "ok-cached" if cached else "ok", folder, digests


def fetch(acc, data_dir):
    err = ""
    for attempt in range(RETRIES):
        try:
            return fetch_once(acc, data_dir)
        except Exception as e:  # network errors: retry, then report; rerun to retry again
            err = f"error:{type(e).__name__}:{e}"
            time.sleep(2 + 3 * attempt)
    return acc, err, "", []


def main():
    pairs, data_dir, log = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    accs = set()
    with open(pairs, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            accs.update((row["acc_a"], row["acc_b"]))
    accs = sorted(accs)
    old = {}
    if log.exists():
        for ln in log.read_text().splitlines()[1:]:
            old[ln.split("\t")[0]] = ln
    done = 0
    with ThreadPoolExecutor(WORKERS) as ex:
        for acc, status, folder, digests in ex.map(lambda a: fetch(a, data_dir), accs):
            old[acc] = "\t".join([acc, "ok" if status.startswith("ok") else status, folder] + digests)
            done += 1
            if done % 500 == 0:
                print(f"  {done} of {len(accs)}", file=sys.stderr, flush=True)
    with open(log, "w", newline="\n") as fh:
        fh.write("accession\tstatus\tfolder\tmd5_gff\tmd5_protein\n")
        for acc in sorted(old):
            fh.write(old[acc] + "\n")
    bad = [a for a in accs if old[a].split("\t")[1] != "ok"]
    print(f"done: {len(accs) - len(bad)} of {len(accs)} verified")
    for a in bad:
        print("  FAILED", old[a])


if __name__ == "__main__":
    main()
