"""Download the four Pfam profiles the gene search uses, from InterPro.

    PF04552  Sigma54_DBD   sigma-54 DNA-binding domain
    PF00309  Sigma54_AID   sigma-54 activator-interacting domain
    PF04963  Sigma54_CBD   sigma-54 core-binding domain
    PF01541  GIY-YIG       GIY-YIG nuclease domain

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
    "PF04552": "5b0befc29c07e3a8500740408514d6e1",
    "PF00309": "b7fe70ba7ecd5b773fa9b20155aa4006",
    "PF04963": "a878ddfe838d7e52887c23f1716cc9a3",
    "PF01541": "b57abafa9c1cda03ab7151918408c502",
}


def main():
    out = Path(sys.argv[1]) / "pfam"
    out.mkdir(parents=True, exist_ok=True)
    for acc, md5 in MD5.items():
        request = urllib.request.Request(URL.format(acc), headers={"User-Agent": "cc228_rerun"})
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
