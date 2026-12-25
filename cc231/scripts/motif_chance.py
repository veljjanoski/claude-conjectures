"""How many motif copies are expected by chance: the same search with scrambled motifs.

For every genome in LIST.tsv it counts copies (both strands, 0, 1 and 2 mismatches) of
  the page's motif                TTCCG[A/T]TACCTGGCAC
  the motif read backwards        CACGGTCCAT[A/T]GCCTT   (same letters, not the reverse complement)
  three fixed shuffles of it      (same letters in another order, drawn once with a fixed seed)
A scrambled motif has the same length and the same letters, so its count estimates how
many "copies" of the real motif are chance matches in these genomes.

Usage:
    python -I motif_chance.py LIST.tsv DATA_DIR OUT.tsv [workers=6]
"""
import csv
import glob
import random
import sys
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gun4lib import MOTIF, find_motif, read_fasta  # noqa: E402


def patterns():
    out = [("page motif", MOTIF), ("motif read backwards", MOTIF[::-1])]
    rng = random.Random(231)
    letters = list(MOTIF)
    seen = {MOTIF, MOTIF[::-1]}
    while len(out) < 5:
        rng.shuffle(letters)
        p = "".join(letters)
        if p not in seen:
            seen.add(p)
            out.append((f"shuffle {len(out) - 1}", p))
    return out


PATTERNS = patterns()


def _job(args):
    acc, data_dir = args
    files = glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.fna.gz"))
    counts = Counter()
    if not files:
        return acc, None
    for _, seq in read_fasta(files[0]):
        seq = seq.upper()
        for name, pat in PATTERNS:
            for _, _, mm in find_motif(seq, 2, pat):
                counts[(name, mm)] += 1
    return acc, counts


def main():
    listing, data_dir, out = sys.argv[1:4]
    workers = 6
    for a in sys.argv[4:]:
        if a.startswith("workers="):
            workers = min(6, int(a.split("=")[1]))
    with open(listing, newline="") as fh:
        accs = [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
    total, n = Counter(), 0
    with Pool(workers) as pool:
        for acc, counts in pool.imap_unordered(_job, [(a, data_dir) for a in accs], chunksize=8):
            if counts is None:
                continue
            n += 1
            total.update(counts)
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["pattern", "sequence", "genomes", "copies_0_mismatch", "copies_1_mismatch",
                    "copies_2_mismatch"])
        for name, pat in PATTERNS:
            w.writerow([name, pat, n] + [total[(name, m)] for m in (0, 1, 2)])
    print(open(out).read())


if __name__ == "__main__":
    main()
