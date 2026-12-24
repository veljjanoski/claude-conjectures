"""Search a list of genomes for 5S genes with a duplicated profile.

Each genome is searched on its own, so E-values are per genome.

Writes OUT_PREFIX.hits.tsv (one row per hit, E-value up to 1) and
OUT_PREFIX.genomes.tsv (one row per genome, also those with no hit).

Usage:
    python -I scan.py LIST.tsv DATA_DIR PROFILE_x2.hmm OUT_PREFIX [WORKERS]
"""
import csv
import glob
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fives  # noqa: E402

FLANK = 150
HIT_COLS = ["accession", "contig", "contig_len", "strand", "start", "end", "bits",
            "evalue", "hmm_from", "hmm_to", "a", "b", "c5", "d", "first", "last",
            "covered", "repeat", "room_before", "room_after", "positions", "seq",
            "flank_before", "flank_after", "hmm_text", "target_text"]
_hmm = None


def ranges(positions):
    """[3,4,5,9] -> '3-5,9-9'"""
    out, start, prev = [], None, None
    for p in sorted(set(positions)):
        if start is None:
            start = prev = p
        elif p == prev + 1:
            prev = p
        else:
            out.append(f"{start}-{prev}")
            start = prev = p
    if start is not None:
        out.append(f"{start}-{prev}")
    return ",".join(out)


def unranges(text):
    out = []
    for part in text.split(","):
        if part:
            lo, hi = part.split("-")
            out.extend(range(int(lo), int(hi) + 1))
    return out


def genome_path(data_dir, acc):
    found = sorted(glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.fna.gz")))
    return found[0] if found else None


def flanks(contigs, hit, size=FLANK):
    """Sequence before and after a hit, in the gene's direction."""
    seq = dict(contigs)[hit["contig"]]
    left = seq[max(0, hit["start"] - size):hit["start"]]
    right = seq[hit["end"]:hit["end"] + size]
    if hit["strand"] == "+":
        return left, right
    return fives.revcomp(right), fives.revcomp(left)


def hit_rows(acc, contigs, hmm):
    L = hmm.M // 2
    rows = []
    for h in fives.search(hmm, contigs):
        row = dict(h, accession=acc, evalue=f"{h['evalue']:.6g}",
                   positions=ranges(h["positions"]))
        row.update(fives.measures(h["positions"], L))
        row["flank_before"], row["flank_after"] = flanks(contigs, h)
        rows.append([row[c] for c in HIT_COLS])
    return rows


def init(hmm_path):
    global _hmm
    _hmm = fives.load_hmm(hmm_path)


def work(job):
    acc, path = job
    if path is None:
        return acc, "no-file", 0, 0, []
    try:
        contigs = fives.read_fasta(path)
        rows = hit_rows(acc, contigs, _hmm)
        return acc, "ok", len(contigs), sum(len(s) for _, s in contigs), rows
    except Exception as e:  # report and go on; the genome is listed as failed
        return acc, f"error:{type(e).__name__}:{e}", 0, 0, []


def main():
    listing, data_dir, hmm_path, prefix = sys.argv[1:5]
    workers = min(int(sys.argv[5]), 6) if len(sys.argv) > 5 else 4
    with open(listing, newline="", encoding="utf-8") as fh:
        accs = sorted({r["accession"] for r in csv.DictReader(fh, delimiter="\t")})
    jobs = [(a, genome_path(data_dir, a)) for a in accs]
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    done = 0
    with Pool(workers, initializer=init, initargs=(hmm_path,)) as pool, \
            open(prefix + ".hits.tsv", "w", newline="\n") as hits, \
            open(prefix + ".genomes.tsv", "w", newline="\n") as gen:
        hits.write("\t".join(HIT_COLS) + "\n")
        gen.write("accession\tstatus\tcontigs\tbases\thits\n")
        for acc, status, n, bases, rows in pool.imap(work, jobs, chunksize=4):
            gen.write(f"{acc}\t{status}\t{n}\t{bases}\t{len(rows)}\n")
            for row in rows:
                hits.write("\t".join(str(v) for v in row) + "\n")
            done += 1
            if done % 500 == 0:
                print(f"  {done} of {len(jobs)}", file=sys.stderr, flush=True)
    print(f"searched {done} genomes")


if __name__ == "__main__":
    main()
