"""Build the 5S profiles of the re-run.

The page used "a tandemly duplicated profile of Asgard 5S genes" and did not
publish it. Here:

  rfam        all 712 sequences of Rfam's RF00001 seed alignment, consensus
              columns only (120 positions).
  asgard      5S genes found in the Asgard genomes with the rfam profile,
              rebuilt twice (search, collect, rebuild). Genes found as permuted
              are put back in ordinary order by their own alignment.
  asgard_ord  the same, but built only from genes that line up in ordinary
              order (no hit that crosses the middle is used at any round).

Each is written once (L positions) and duplicated (2L positions).

Usage:
    python -I build_profile.py RF00001.seed.sto LIST.tsv DATA_DIR OUT_DIR [WORKERS]
"""
import csv
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fives  # noqa: E402
import scan   # noqa: E402

ROUNDS = 2
MIN_COVERED = 100     # of 120 positions: use near-complete genes only
SEED_MAX_E = 1e-3
MAX_REPEAT = 10       # positions covered twice by one hit


def folded_row(hit, L):
    """One alignment row of L columns from a hit on the duplicated profile.
    Letters lined up with position p go to column (p-1) mod L; a permuted gene
    is thereby put back in ordinary order. If two letters land on one column
    (the two ends of a permuted gene can overlap by a few positions), the
    first is kept."""
    row = ["-"] * L
    pos = hit["hmm_from"]
    for h, t in zip(hit["hmm_text"], hit["target_text"]):
        if h == ".":
            continue
        if t != "-":
            col = (pos - 1) % L
            if row[col] == "-" and t in "ACGT":
                row[col] = t
        pos += 1
    return "".join(row)


def usable(hit, L, ordinary_only):
    if hit["evalue"] > SEED_MAX_E:
        return False
    m = fives.measures(hit["positions"], L)
    if m["covered"] < MIN_COVERED or m["repeat"] > MAX_REPEAT:
        return False          # a fragment, or more than one gene in one hit
    crosses = m["a"] >= fives.B_MIN and m["d"] >= fives.B_MIN
    return not (ordinary_only and crosses)


_hmm = None


def init(hmm_path):
    global _hmm
    _hmm = fives.load_hmm(hmm_path)


def work(path):
    return fives.search(_hmm, fives.read_fasta(path))


def collect(hmm_path, paths, workers, ordinary_only):
    hmm = fives.load_hmm(hmm_path)
    L = hmm.M // 2
    rows = set()
    with Pool(workers, initializer=init, initargs=(hmm_path,)) as pool:
        for hits in pool.imap(work, paths, chunksize=4):
            for h in hits:
                if usable(h, L, ordinary_only):
                    rows.add(folded_row(h, L))
    return sorted(rows)


def main():
    seed, listing, data_dir, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
    workers = min(int(sys.argv[5]), 6) if len(sys.argv) > 5 else 4
    out.mkdir(parents=True, exist_ok=True)
    rows, gc = fives.read_stockholm(seed)
    aligned, structure = fives.consensus_rows(rows, gc)
    (out / "structure.txt").write_text(structure + "\n", newline="\n")
    fives.save_hmm(fives.build_hmm("5S_rfam", aligned, 1), out / "rfam.hmm")
    fives.save_hmm(fives.build_hmm("5S_rfam_x2", aligned, 2), out / "rfam_x2.hmm")
    print(f"rfam: {len(aligned)} sequences, {len(aligned[0])} positions")

    with open(listing, newline="", encoding="utf-8") as fh:
        accs = sorted({r["accession"] for r in csv.DictReader(fh, delimiter="\t")
                       if r["group"] == "asgard"})
    paths = [p for p in (scan.genome_path(data_dir, a) for a in accs) if p]
    print(f"asgard genomes with a sequence file: {len(paths)} of {len(accs)}")
    for name, ordinary_only in (("asgard", False), ("asgard_ord", True)):
        current = str(out / "rfam_x2.hmm")
        for rnd in range(1, ROUNDS + 1):
            got = collect(current, paths, workers, ordinary_only)
            tag = name if rnd == ROUNDS else f"{name}_round{rnd}"
            with open(out / f"{tag}.aln.txt", "w", newline="\n") as fh:
                fh.write("\n".join(got) + "\n")
            fives.save_hmm(fives.build_hmm(f"5S_{tag}", got, 1), out / f"{tag}.hmm")
            current = str(out / f"{tag}_x2.hmm")
            fives.save_hmm(fives.build_hmm(f"5S_{tag}_x2", got, 2), current)
            print(f"{name} round {rnd}: {len(got)} distinct genes")


if __name__ == "__main__":
    main()
