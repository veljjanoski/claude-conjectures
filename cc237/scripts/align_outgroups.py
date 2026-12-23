"""Line up the page's outgroup genomes against each polarised species' reference.

The page (section 3) names eight species and lists 14 "outgroup genomes"
("two congeneric assemblies per polarized species"), but says which two go
with which species only for one example. This script lines up, with the same
aligner as for the species' own genomes (align.py), every listed outgroup
genome of the same genus and of another GTDB species, and ranks them by the
share of the reference they line up with.

Rule used downstream (fit_outgroup.py): the two with the largest share are
the species' outgroups; where a third lines up with at least MIN_SHARE, the
variant "next_outgroups" uses ranks 2 and 3 instead.

Writes
  OUT_DIR/<species>.npz        outs  uint8 [outgroup, reference position], in
                               rank order (4 = not lined up); accessions
  RESULTS_DIR/outgroup_choice.tsv   one row per species x candidate

Usage:
    python -I align_outgroups.py PAGE_NAMED_GENOMES.tsv DATA_DIR OUT_DIR RESULTS_DIR [WORKERS]
"""
import csv
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import align  # noqa: E402
import periodicity as P  # noqa: E402
from align_species import genome_file, slug  # noqa: E402

SPECIES = ("Prevotella melaninogenica", "Prevotella melaninogenica_B", "Prevotella nanceiensis",
           "Prevotella intermedia", "Prevotella jejuni", "Prevotella sp963644035",
           "Alloprevotella tannerae", "UBA6398 sp963660485")          # page section 3, "Inputs"
# listed by the page under "Outgroup genomes" and also one of its species references
ALSO_OUTGROUP = ("GCF_018127965.1",)
MIN_SHARE = 0.2


def one(job):
    species, ref_acc, cands, data_dir, out_dir = job
    ref = align.Reference(P.read_fasta(genome_file(data_dir, ref_acc)))
    rows = []
    for acc, name in cands:
        c = align.call_bases(ref, P.read_fasta(genome_file(data_dir, acc)))
        both = (c < 4) & (ref.codes < 4)
        rows.append((both.sum() / (ref.codes < 4).sum(), ((c != ref.codes) & both).sum() / max(both.sum(), 1),
                     acc, name, c))
    rows.sort(key=lambda r: (-r[0], r[2]))
    keep = [r for r in rows if r[0] >= MIN_SHARE]
    np.savez_compressed(Path(out_dir) / (slug(species) + ".npz"), outs=np.stack([r[4] for r in keep]),
                        accessions=np.array([r[2] for r in keep]))
    return [(species, ref_acc, r[2], r[3], f"{r[0]:.4f}", f"{r[1]:.4f}", i + 1,
             "outgroup" if i < 2 else ("next" if r[0] >= MIN_SHARE else "not_used"))
            for i, r in enumerate(rows)]


def main():
    listing, data_dir, out_dir, results = sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4])
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(listing, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    ref = {r["gtdb_species"]: r["accession"] for r in rows if r["role"] == "page_periodic_reference"}
    cands = [(r["accession"], r["gtdb_species"]) for r in rows
             if r["role"] == "page_outgroup" or r["accession"] in ALSO_OUTGROUP]
    jobs = [(s, ref[s], [c for c in cands if c[1] != s and c[1].split()[0] == s.split()[0]],
             data_dir, str(out_dir)) for s in SPECIES]
    with Pool(workers) as pool, open(results / "outgroup_choice.tsv", "w", newline="\n") as fh:
        fh.write("species\treference\tcandidate\tcandidate_species\tlined_up_share\tmismatch\trank\tuse\n")
        for res in pool.imap(one, jobs):
            for r in res:
                fh.write("\t".join(str(v) for v in r) + "\n")
            print(res[0][0], [(r[2], r[4], r[7]) for r in res[:4]], flush=True)


if __name__ == "__main__":
    main()
