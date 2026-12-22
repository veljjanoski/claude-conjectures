"""Match spacers for every sister pair and write one table per pair.

For each row of PAIRS.tsv whose two genomes are in DATA_DIR/genomes/, writes
OUT_DIR/<pair_id>.tsv.gz with one line per matched spacer whose length differs
between the two genomes (both lengths >= 1 bp), and one line to
OUT_DIR/_summary.tsv with the per-type totals (including unchanged spacers).
Pairs that already have a table are skipped, so the run can be resumed.

Usage:
    python -I run_pairs.py PAIRS.tsv DATA_DIR OUT_DIR [workers]
"""
import csv
import gzip
import math
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import spacers  # noqa: E402

COLUMNS = ["type", "len_a", "len_b", "contig_min", "cont", "bound_ok", "ctx", "rep", "ident",
           "a_left", "a_right", "b_left", "b_right"]
TYPES = ("divergent", "tandem", "convergent")


def genome_files(data_dir, acc):
    folder = data_dir / "genomes" / acc
    gff = list(folder.glob("*_genomic.gff.gz"))
    faa = list(folder.glob("*_protein.faa.gz"))
    if len(gff) == 1 and len(faa) == 1:
        return gff[0], faa[0]
    return None


def run_one(job):
    pair_id, acc_a, acc_b, data_dir, out_dir = job
    fa, fb = genome_files(data_dir, acc_a), genome_files(data_dir, acc_b)
    if fa is None or fb is None:
        return pair_id, "missing-files", None
    try:
        rows, n_orth = spacers.match_spacers(spacers.load_genome(*fa), spacers.load_genome(*fb))
    except Exception as e:  # report and carry on; a bad file must not stop the run
        return pair_id, f"error:{type(e).__name__}:{e}", None
    summary = {"orthologs": n_orth}
    for t in TYPES:
        summary[t + "_matched"] = summary[t + "_changed"] = 0
    tmp = out_dir / (pair_id + ".part")
    with gzip.open(tmp, "wt", newline="\n") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            if r["len_a"] < 1 or r["len_b"] < 1:
                continue
            summary[r["type"] + "_matched"] += 1
            if r["len_a"] == r["len_b"]:
                continue
            summary[r["type"] + "_changed"] += 1
            # rounded DOWN to 4 places, so "cont >= 0.2" on the file agrees
            # exactly with the test on the underlying fraction
            r = dict(r, cont=f"{math.floor(r['cont'] * 10000 + 1e-9) / 10000:.4f}")
            fh.write("\t".join(str(r[c]) for c in COLUMNS) + "\n")
    tmp.replace(out_dir / (pair_id + ".tsv.gz"))
    return pair_id, "ok", summary


def main():
    pairs, data_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 10
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    with open(pairs, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if not (out_dir / (row["pair_id"] + ".tsv.gz")).exists():
                jobs.append((row["pair_id"], row["acc_a"], row["acc_b"], data_dir, out_dir))
    summary_path = out_dir / "_summary.tsv"
    fields = ["pair_id", "status", "orthologs"] + [t + s for t in TYPES for s in ("_matched", "_changed")]
    new_file = not summary_path.exists()
    done = 0
    with Pool(workers) as pool, open(summary_path, "a", newline="\n") as fh:
        if new_file:
            fh.write("\t".join(fields) + "\n")
        for pair_id, status, summary in pool.imap_unordered(run_one, jobs):
            vals = [pair_id, status] + [str((summary or {}).get(f, "")) for f in fields[2:]]
            fh.write("\t".join(vals) + "\n")
            fh.flush()
            done += 1
            if done % 200 == 0:
                print(f"  {done} of {len(jobs)}", file=sys.stderr, flush=True)
    print(f"done: {done} pairs processed, {len(jobs) - done} left")


if __name__ == "__main__":
    main()
