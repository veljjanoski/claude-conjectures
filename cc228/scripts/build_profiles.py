"""Build the two family profiles used to recognise the predicted nuclease.

The page recognises the gene with its own, unpublished model. Here the model
is built from the page's seed records only:

  1. The seed protein is the one predicted in NZ_AP021884.1 at 418,631-419,866
     (Sulfuriferula plumbiphila; the copy with repeats 138 bp and 1 kb
     downstream).
  2. Pfam's Sigma54_DBD model marks its sigma-54-like part. The protein is cut
     there into a "DBD part" (the Pfam envelope) and a "nuclease part"
     (everything after it).
  3. Each part is searched iteratively (jackhmmer, at most 5 rounds, inclusion
     E-value 1e-10) against the proteins of the small trial set that carry
     neither of the two sigma-54 domains the page excludes (Sigma54_AID,
     Sigma54_CBD). The profile of the last round is saved.

Usage:
    python -I build_profiles.py SMALL_SET.tsv DATA_DIR OUT_DIR
Writes OUT_DIR/cc228_dbd.hmm, cc228_nuc.hmm and build_profiles.log.
"""
import csv
import gzip
import sys
from pathlib import Path

import pyhmmer
from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence

SEED_GENOME = "GCF_009938015.1"
SEED_CONTIG = "NZ_AP021884.1"
SEED_SPAN = (418631, 419866)
INC_E = 1e-10
ROUNDS = 5
Z = 1e6                      # fixed search-space size, so E-values do not depend on the pool


def load_hmm(path):
    with pyhmmer.plan7.HMMFile(str(path)) as fh:
        return fh.read()


def main():
    listing, data_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    abc = Alphabet.amino()
    with open(listing, newline="") as fh:
        accs = sorted(r["accession"] for r in csv.DictReader(fh, delimiter="\t"))
    seqs, text = [], {}
    for acc in accs:
        with gzip.open(data_dir / "work" / acc / "proteins.faa.gz", "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    name = acc + "|" + line[1:].strip()
                else:
                    text[name] = line.strip()
    # the seed protein, by position
    seed = None
    with gzip.open(data_dir / "work" / SEED_GENOME / "genes.tsv.gz", "rt") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["contig"] == SEED_CONTIG and int(row["begin"]) <= SEED_SPAN[1] \
                    and int(row["end"]) >= SEED_SPAN[0]:
                seed = f"{SEED_GENOME}|{SEED_CONTIG}|{row['gene']}"
    log = [f"seed protein: {seed}, {len(text[seed])} aa"]
    names = sorted(text)
    block = DigitalSequenceBlock(abc, [TextSequence(name=n, sequence=text[n]).digitize(abc)
                                       for n in names])
    pf = data_dir / "pfam"
    dbd, aid, cbd = (load_hmm(pf / f"{p}.hmm") for p in ("PF04552", "PF00309", "PF04963"))
    excluded = set()
    for hmm, hits in zip((aid, cbd), pyhmmer.hmmsearch([aid, cbd], block, cpus=4, bit_cutoffs="gathering")):
        excluded.update(h.name for h in hits if h.included)
    log.append(f"pool: {len(names)} proteins, {len(excluded)} with Sigma54_AID or Sigma54_CBD left out")
    pool = DigitalSequenceBlock(abc, [s for s in block if s.name not in excluded])
    # cut the seed at the Pfam envelope
    seed_block = DigitalSequenceBlock(abc, [TextSequence(name=seed, sequence=text[seed]).digitize(abc)])
    (hits,) = pyhmmer.hmmsearch([dbd], seed_block, cpus=1)
    dom = hits[0].best_domain
    a, b = dom.env_from, dom.env_to
    log.append(f"Pfam Sigma54_DBD on the seed: score {hits[0].score:.1f}, envelope {a}-{b}")
    parts = {"cc228_dbd": text[seed][a - 1:b], "cc228_nuc": text[seed][b:]}
    for name, part in parts.items():
        query = TextSequence(name=name, sequence=part).digitize(abc)
        last = None
        (rounds,) = pyhmmer.hmmer.jackhmmer(query, pool, max_iterations=ROUNDS, cpus=4,
                                            E=1e-3, incE=INC_E, incdomE=INC_E, Z=Z, domZ=Z,
                                            checkpoints=True)
        for it in rounds:
            n = sum(1 for h in it.hits if h.included)
            log.append(f"{name} ({len(part)} aa) round {it.iteration}: {n} included, converged {it.converged}")
            last = it
        hmm = last.hmm
        hmm.name = name
        with open(out_dir / f"{name}.hmm", "wb") as fh:
            hmm.write(fh)
        for h in sorted(last.hits, key=lambda h: -h.score):
            if h.included:
                log.append(f"  {h.name}\t{len(text[h.name])} aa\t{h.score:.1f}")
    (out_dir / "build_profiles.log").write_text("\n".join(log) + "\n", newline="\n")
    print("\n".join(l for l in log if not l.startswith("  ")))


if __name__ == "__main__":
    main()
