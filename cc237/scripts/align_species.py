"""Line up every genome of each species against the species' reference.

For each species in SPECIES_SETS.tsv (written by build_listing.py) runs
align.call_bases for every listed genome that was downloaded and writes
OUT_DIR/<species>.npz with
    calls      uint8 [genome, reference position]; row 0 is the reference
               itself; 0-3 = A C G T, 4 = uncalled
    accessions the genome of each row
    starts     start of each reference contig in the joined coordinate
    names      reference contig names
The reference contigs are joined with one N between them (align.concat).

Usage:
    python -I align_species.py SPECIES_SETS.tsv DATA_DIR OUT_DIR [WORKERS]
"""
import csv
import glob
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import align  # noqa: E402
import periodicity as P  # noqa: E402


def slug(species):
    return species.replace(" ", "_")


def genome_file(data_dir, acc):
    files = glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.fna.gz"))
    return files[0] if len(files) == 1 else None


def one(job):
    species, ref_acc, accs, data_dir, out_dir = job
    out = Path(out_dir) / (slug(species) + ".npz")
    ref = align.Reference(P.read_fasta(genome_file(data_dir, ref_acc)))
    rows, used = [ref.codes.copy()], [ref_acc]
    for acc in accs:
        f = genome_file(data_dir, acc)
        if f is None:
            print(f"  {species}: {acc} not downloaded, skipped", flush=True)
            continue
        rows.append(align.call_bases(ref, P.read_fasta(f)))
        used.append(acc)
    calls = np.stack(rows)
    np.savez_compressed(out, calls=calls, accessions=np.array(used), starts=ref.starts,
                        names=np.array(ref.names))
    frac = (calls[1:] < 4).mean(axis=1) / max((calls[0] < 4).mean(), 1e-9)
    return species, len(used), float(np.median(frac)) if len(frac) else float("nan")


def main():
    listing, data_dir, out_dir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    out_dir.mkdir(parents=True, exist_ok=True)
    ref, members = {}, {}
    with open(listing, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["is_reference"] == "1":
                ref[row["species"]] = row["accession"]
            else:
                members.setdefault(row["species"], []).append(row["accession"])
    jobs = [(s, ref[s], members.get(s, []), data_dir, str(out_dir)) for s in sorted(ref)]
    with Pool(workers) as pool:
        for species, n, frac in pool.imap_unordered(one, jobs):
            print(f"{species}\t{n} genomes\tmedian share of the reference lined up: {frac:.3f}",
                  flush=True)


if __name__ == "__main__":
    main()
