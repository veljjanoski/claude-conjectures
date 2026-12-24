"""List genome assemblies at NCBI, with the facts needed to describe them.

Two modes:

    python -I ncbi_listing.py taxon TAXID FIRST_DATE LAST_DATE OUT.tsv
        every assembly under the NCBI taxon released between the two dates
        (YYYY-MM-DD, inclusive). The page: "Pelagibacterales assemblies
        released by NCBI between September 3, 2025, and December 3, 2026".

    python -I ncbi_listing.py accessions LIST.tsv OUT.tsv
        the assemblies named in column `accession` of LIST.tsv.

OUT.tsv columns: accession, paired_accession, organism, release_date,
assembly_level, bioproject, biosample, source (isolate, metagenome,
single cell, environmental sample, as NCBI's notes say), contigs, letters,
contig_n50, status.

Uses NCBI's Datasets API (version 2). The raw answers are not kept.
"""
import csv
import json
import sys
import time
import urllib.parse
import urllib.request

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
COLS = ["accession", "paired_accession", "organism", "release_date", "assembly_level",
        "bioproject", "biosample", "source", "contigs", "letters", "contig_n50", "status"]


def get(url, tries=5):
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "python-urllib",
                                                       "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception as e:           # network trouble or rate limit: wait and retry
            last = e
            time.sleep(3 + 5 * attempt)
    raise last


def source_of(report):
    info = report.get("assembly_info", {})
    notes = " ".join(info.get("genome_notes", []) or []).lower()
    attrs = {a.get("name"): a.get("value", "") for a in
             (info.get("biosample", {}) or {}).get("attributes", []) or []}
    if "single cell" in notes or "single cell" in (info.get("assembly_method", "") or "").lower():
        return "single cell"
    if "metagenome" in notes:
        return "metagenome"
    if "environmental" in notes:
        return "environmental sample"
    if attrs.get("metagenomic", "").lower() in ("1", "true", "yes"):
        return "metagenome"
    return "isolate"


def row_of(report):
    info = report.get("assembly_info", {})
    stats = report.get("assembly_stats", {})
    return {
        "accession": report.get("accession", ""),
        "paired_accession": report.get("paired_accession", ""),
        "organism": report.get("organism", {}).get("organism_name", ""),
        "release_date": info.get("release_date", ""),
        "assembly_level": info.get("assembly_level", ""),
        "bioproject": info.get("bioproject_accession", ""),
        "biosample": (info.get("biosample", {}) or {}).get("accession", ""),
        "source": source_of(report),
        "contigs": stats.get("number_of_contigs", ""),
        "letters": stats.get("total_sequence_length", ""),
        "contig_n50": stats.get("contig_n50", ""),
        "status": info.get("assembly_status", ""),
    }


def by_taxon(taxid, first, last):
    token, rows = "", []
    while True:
        q = {"page_size": "1000", "filters.first_release_date": first + "T00:00:00Z",
             "filters.last_release_date": last + "T23:59:59Z"}
        if token:
            q["page_token"] = token
        d = get(f"{API}/genome/taxon/{taxid}/dataset_report?" + urllib.parse.urlencode(q))
        rows.extend(row_of(r) for r in d.get("reports", []))
        token = d.get("next_page_token", "")
        print(f"  {len(rows)} of {d.get('total_count')}", file=sys.stderr, flush=True)
        if not token:
            return rows


def by_accession(accs):
    rows = []
    for i in range(0, len(accs), 100):
        chunk = accs[i:i + 100]
        token = ""
        while True:
            q = {"page_size": "1000"}
            if token:
                q["page_token"] = token
            d = get(f"{API}/genome/accession/{urllib.parse.quote(','.join(chunk))}/dataset_report?"
                    + urllib.parse.urlencode(q))
            rows.extend(row_of(r) for r in d.get("reports", []))
            token = d.get("next_page_token", "")
            if not token:
                break
        print(f"  {min(i + 100, len(accs))} of {len(accs)}", file=sys.stderr, flush=True)
    return rows


def main():
    mode = sys.argv[1]
    if mode == "taxon":
        taxid, first, last, out = sys.argv[2:6]
        rows = by_taxon(taxid, first, last)
    elif mode == "accessions":
        listing, out = sys.argv[2:4]
        with open(listing, newline="", encoding="utf-8") as fh:
            accs = [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
        rows = by_accession(accs)
        got = {r["accession"] for r in rows}
        for a in accs:
            if a not in got:
                rows.append({**{c: "" for c in COLS}, "accession": a, "status": "not-found"})
    else:
        sys.exit("mode must be taxon or accessions")
    rows.sort(key=lambda r: r["accession"])
    with open(out, "w", newline="\n", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} assemblies")


if __name__ == "__main__":
    main()
