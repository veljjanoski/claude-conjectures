"""Download the Pfam profiles the gene search uses, from InterPro.

    PF00239  Resolvase        catalytic domain of serine recombinases
    PF02796  HTH_7            DNA-binding end of resolvases and invertases
    PF07508  Recombinase      second domain of LARGE serine recombinases
    PF13408  Zn_ribbon_recom  zinc ribbon of large serine recombinases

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
    "PF00239": "9ac1488ded4f7883eced0821f86a44eb",
    "PF02796": "cba6c1cd93422627099d44e0526f146e",
    "PF07508": "82a6bc5eb9144e789938089d4b7ef114",
    "PF13408": "4f9e2dec8d6eae92d9a00de3919d5298",
}


def main():
    out = Path(sys.argv[1]) / "pfam"
    out.mkdir(parents=True, exist_ok=True)
    for acc, md5 in MD5.items():
        request = urllib.request.Request(URL.format(acc), headers={"User-Agent": "cc225_rerun"})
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
