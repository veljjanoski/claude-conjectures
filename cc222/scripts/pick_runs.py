"""Choose the sequencing runs that are read: which RNA runs, which DNA runs
for the baseline, and which DNA runs for the contig check.

The page names studies, not runs. This script takes ENA's list of runs for
each study the page names (downloaded into SRA_DIR as <study>.tsv when the
file is not there yet) and draws, with a fixed seed:

    read_runs.tsv    every RNA run of the study RNA_STUDY (role "rna") and
                     DNA_PER_STUDY shotgun DNA runs from each study of
                     DNA_STUDIES (role "dna")
    logan_runs.tsv   LOGAN_N shotgun DNA runs of at least 1,000,000,000 letters
                     from all the studies

ENA's lists can change; the two files in data/_listing are the record of what
was used.

Usage:
    python -I pick_runs.py SRA_DIR LISTING_DIR
"""
import csv
import random
import sys
import urllib.request
from pathlib import Path

STUDIES = ["ERP006155", "ERP145240", "SRP184429", "SRP199679", "SRP285487", "SRP364995", "SRP388825",
           "SRP397785", "SRP409416", "SRP438213", "SRP471738", "SRP494906", "SRP495963", "SRP496991",
           "SRP497484", "SRP509359", "SRP509749", "SRP541958", "SRP553284", "SRP562826", "SRP607848",
           "SRP635259", "SRP654300", "SRP696641", "SRP717757"]
RNA_STUDY = "SRP562826"
DNA_STUDIES = ["SRP541958", "SRP471738"]
DNA_PER_STUDY = 5
LOGAN_N = 60
SEED = 222
FIELDS = ("run_accession,study_accession,secondary_study_accession,library_source,library_strategy,"
          "library_layout,library_selection,instrument_model,read_count,base_count,fastq_ftp,fastq_md5,"
          "fastq_bytes,sample_accession,sample_title")
URL = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields={}&format=tsv"


def runs_of(sra_dir, study, need_files=False):
    """ENA's runs of a study. `<study>_files.tsv` (with file addresses) is used when present."""
    full = sra_dir / f"{study}_files.tsv"
    plain = sra_dir / f"{study}.tsv"
    path = full if full.exists() else plain
    if not path.exists() or (need_files and path is plain and "fastq_ftp" not in plain.read_text(
            encoding="utf-8").split("\n", 1)[0]):
        req = urllib.request.Request(URL.format(study, FIELDS), headers={"User-Agent": "python-urllib"})
        with urllib.request.urlopen(req, timeout=120) as r:
            full.write_bytes(r.read())
        path = full
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def shotgun_dna(r):
    return r["library_source"] == "METAGENOMIC" and r["library_strategy"] == "WGS"


def main():
    sra_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    sra_dir.mkdir(parents=True, exist_ok=True)

    rna = sorted(runs_of(sra_dir, RNA_STUDY, True), key=lambda r: r["run_accession"])
    out = [dict(r, role="rna") for r in rna]
    rng = random.Random(SEED)
    for study in DNA_STUDIES:
        rows = sorted((r for r in runs_of(sra_dir, study, True) if shotgun_dna(r) and r["fastq_ftp"]),
                      key=lambda r: r["run_accession"])
        out += [dict(r, role="dna") for r in sorted(rng.sample(rows, DNA_PER_STUDY),
                                                    key=lambda r: r["run_accession"])]
    with open(out_dir / "read_runs.tsv", "w", newline="\n", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, list(rna[0].keys()) + ["role"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)

    pool = []
    for study in sorted(STUDIES):
        for r in runs_of(sra_dir, study):
            if shotgun_dna(r) and int(r["base_count"] or 0) >= 1_000_000_000:
                pool.append((r["run_accession"], study, r["base_count"]))
    pool.sort()
    pick = sorted(random.Random(SEED).sample(pool, LOGAN_N))
    with open(out_dir / "logan_runs.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("run_accession\tsecondary_study_accession\tbase_count\n")
        for p in pick:
            fh.write("\t".join(p) + "\n")
    print(f"{len(out)} runs to read ({len(rna)} RNA), {len(pick)} of {len(pool)} DNA runs for the contig check")


if __name__ == "__main__":
    main()
