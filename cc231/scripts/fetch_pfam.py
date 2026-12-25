"""Download the three Pfam profiles this re-run uses, from InterPro.

    PF01797  Y1_Tnp   Y1 transposase (IS200-like, also the REP-associated ones)
    PF05419  GUN4     GUN4 domain
    PF00078  RVT_1    reverse transcriptase

Each file is checked against the MD5 of the copy this re-run used. A different
checksum means Pfam has changed the profile since; the file is kept, and the
scores may then differ slightly.

Usage:
    python -I fetch_pfam.py DATA_DIR        (writes DATA_DIR/pfam/PFxxxxx.hmm)
"""
import gzip
import hashlib
import sys
import time
import urllib.request
from pathlib import Path

URL = "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/{}?annotation=hmm"
MD5 = {
    "PF01797": "22e581bf8a12aadca6d07ad3da63eaad",
    "PF05419": "225b1ad26db1c91950b764c9ae29ea83",
    "PF00078": "928321eb3270634d965e4ffeb46b976a",
}


def main():
    out = Path(sys.argv[1]) / "pfam"
    out.mkdir(parents=True, exist_ok=True)
    for acc, md5 in MD5.items():
        request = urllib.request.Request(URL.format(acc), headers={"User-Agent": "python-urllib"})
        for attempt in range(5):                 # the server now and then answers 404 or 5xx
            try:
                with urllib.request.urlopen(request, timeout=120) as response:
                    data = response.read()
                break
            except OSError:
                if attempt == 4:
                    raise
                time.sleep(5)
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        (out / f"{acc}.hmm").write_bytes(data)
        got = hashlib.md5(data).hexdigest()
        print(acc, "ok" if got == md5 else f"CHANGED (md5 {got}, expected {md5})")


if __name__ == "__main__":
    main()
