"""Ask NCBI for the size, assembly level and notes (such as "derived from metagenome") of every
genome in a listing (no download).

Usage:
    python -I ncbi_sizes.py LIST.tsv OUT.tsv
"""
import csv
import json
import sys
import time
import urllib.request

API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/dataset_report?page_size=200"


def main():
    with open(sys.argv[1], newline="", encoding="utf-8") as fh:
        accs = sorted({r["accession"] for r in csv.DictReader(fh, delimiter="\t")})
    rows = {}
    for i in range(0, len(accs), 100):
        url = API.format("%2C".join(accs[i:i + 100]))
        for attempt in range(5):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    data = json.load(r)
                break
            except OSError:
                if attempt == 4:
                    raise
                time.sleep(5 + 5 * attempt)
        for rep in data.get("reports", []):
            stats, info = rep.get("assembly_stats", {}), rep.get("assembly_info", {})
            rows[rep["accession"]] = (stats.get("total_sequence_length", ""), stats.get("number_of_contigs", ""),
                                      info.get("assembly_level", ""), info.get("assembly_status", ""),
                                      ";".join(info.get("genome_notes", [])),
                                      rep.get("organism", {}).get("organism_name", ""))
        time.sleep(0.4)
    with open(sys.argv[2], "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\ttotal_length\tcontigs\tlevel\tstatus\tgenome_notes\tncbi_name\n")
        for a in accs:
            r = rows.get(a)
            fh.write(a + "\t" + ("\t".join(str(x) for x in r) if r else "\t\t\tnot-found\t\t") + "\n")
    total = sum(int(r[0]) for r in rows.values() if r[0])
    print(f"{len(rows)} of {len(accs)} found; total {total / 1e9:.2f} Gb of sequence")


if __name__ == "__main__":
    main()
