"""List every current NCBI genome assembly of the genera the page names.

Asks the NCBI Datasets API (metadata only, no sequences) for the taxa
Chryseobacterium, Flagellimonas, Muricauda (the older name of Flagellimonas,
still used for many records), Maribacter, Aquimarina and Croceitalea, and
writes one row per assembly.

Usage:
    python -I list_ncbi_assemblies.py OUT.tsv
"""
import json
import sys
import time
import urllib.parse
import urllib.request

TAXA = ("Chryseobacterium", "Flagellimonas", "Muricauda", "Maribacter", "Aquimarina", "Croceitalea")
API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{}/dataset_report?page_size=1000&filters.assembly_version=current"


def get(url):
    for attempt in range(5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
            with urllib.request.urlopen(req, timeout=180) as r:
                return json.load(r)
        except OSError:
            if attempt == 4:
                raise
            time.sleep(5 + 5 * attempt)


def main():
    rows = {}
    for taxon in TAXA:
        token, n = "", 0
        while True:
            url = API.format(taxon) + ("&page_token=" + urllib.parse.quote(token) if token else "")
            d = get(url)
            for r in d.get("reports", []):
                info, stats = r.get("assembly_info", {}), r.get("assembly_stats", {})
                acc = r["accession"]
                rows.setdefault(acc, [
                    acc, r.get("paired_accession", ""), taxon, r["organism"].get("organism_name", ""),
                    str(r["organism"].get("tax_id", "")), info.get("assembly_level", ""),
                    info.get("release_date", ""), str(stats.get("total_sequence_length", "")),
                    str(stats.get("number_of_contigs", "")), info.get("assembly_status", ""),
                    ";".join(info.get("atypical", {}).get("warnings", [])) if info.get("atypical") else "",
                    r.get("source_database", ""),
                ])
                n += 1
            token = d.get("next_page_token", "")
            if not token:
                break
            time.sleep(0.5)
        print(taxon, n, "of", d.get("total_count"), file=sys.stderr)
    with open(sys.argv[1], "w", newline="\n", encoding="utf-8") as fh:
        fh.write("accession\tpaired_accession\tquery_taxon\torganism\ttax_id\tlevel\trelease_date\t"
                 "total_length\tcontigs\tstatus\tatypical\tsource\n")
        for acc in sorted(rows):
            fh.write("\t".join(rows[acc]) + "\n")
    print(len(rows), "assemblies")


if __name__ == "__main__":
    main()
