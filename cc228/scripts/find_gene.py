"""Score every predicted protein against the profiles that define the gene.

For every accession in LIST.tsv, reads DATA_DIR/work/<acc>/proteins.faa.gz and
writes DATA_DIR/work/<acc>/gene_hits.tsv: one row per protein that scores at
least MIN_SCORE bits on a family profile (cc228_dbd, cc228_nuc) or on Pfam's
Sigma54_DBD, with its scores on all six profiles (blank = below MIN_SCORE) and
the position of the best match of each. Which rows count as "the gene" is
decided later (genedef.py), so that the rule can be varied without re-running.

Usage:
    python -I find_gene.py LIST.tsv DATA_DIR PROFILE_DIR WORKERS
PROFILE_DIR holds cc228_dbd.hmm and cc228_nuc.hmm; the four Pfam models are
read from DATA_DIR/pfam.
"""
import csv
import gzip
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

PFAM = {"PF04552": "Sigma54_DBD", "PF00309": "Sigma54_AID", "PF04963": "Sigma54_CBD",
        "PF01541": "GIY-YIG"}
FAMILY = ("cc228_dbd", "cc228_nuc")
PROFILES = list(FAMILY) + list(PFAM.values())
TRIGGER = ("cc228_dbd", "cc228_nuc", "Sigma54_DBD")
MIN_SCORE = 10.0
COLUMNS = ["protein", "contig", "gene", "aa"] + \
          [f"{p}_{x}" for p in PROFILES for x in ("score", "from", "to")] + ["sequence"]

_hmms = None


def load_profiles(data_dir, profile_dir):
    import pyhmmer
    hmms = []
    for name in FAMILY:
        with pyhmmer.plan7.HMMFile(str(Path(profile_dir) / f"{name}.hmm")) as fh:
            hmms.append(fh.read())
    for acc in PFAM:
        with pyhmmer.plan7.HMMFile(str(Path(data_dir) / "pfam" / f"{acc}.hmm")) as fh:
            hmms.append(fh.read())
    return hmms


def score_proteins(hmms, proteins):
    """proteins: list of (name, sequence). Returns {name: {profile: (score, from, to)}}
    for every protein with a match of at least MIN_SCORE bits on one of the
    TRIGGER profiles (whole-protein score; position is the envelope of the
    best-scoring domain). The other profiles are run on those proteins only."""
    import pyhmmer
    from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence
    abc = Alphabet.amino()
    by_name = dict(zip(PROFILES, hmms))

    def search(names, seqs):
        block = DigitalSequenceBlock(abc, [TextSequence(name=n, sequence=s.replace("*", "X")).digitize(abc)
                                           for n, s in seqs])
        for pname, hits in zip(names, pyhmmer.hmmsearch([by_name[n] for n in names], block,
                                                        cpus=1, T=MIN_SCORE, domT=0.0)):
            for h in hits:
                if h.score >= MIN_SCORE and len(h.domains):
                    d = h.best_domain
                    out.setdefault(h.name, {})[pname] = (round(h.score, 1), d.env_from, d.env_to)

    out = {}
    search(list(TRIGGER), proteins)
    if out:
        rest = [p for p in PROFILES if p not in TRIGGER]
        search(rest, [(n, s) for n, s in proteins if n in out])
    return out


def find_one(job):
    global _hmms
    acc, data_dir, profile_dir = job
    work = Path(data_dir) / "work" / acc
    src = work / "proteins.faa.gz"
    if not src.exists():
        return acc, "no-proteins"
    if _hmms is None:
        _hmms = load_profiles(data_dir, profile_dir)
    proteins = []
    with gzip.open(src, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].strip()
            else:
                proteins.append((name, line.strip()))
    seq = dict(proteins)
    scores = score_proteins(_hmms, proteins) if proteins else {}
    tmp = work / "gene_hits.tsv.part"
    with open(tmp, "w", newline="\n") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for name in sorted(scores):
            sc = scores[name]
            if not any(p in sc for p in TRIGGER):
                continue
            contig, gene = name.rsplit("|", 1)
            row = [name, contig, gene, len(seq[name])]
            for p in PROFILES:
                row += list(sc.get(p, ("", "", "")))
            row.append(seq[name])
            fh.write("\t".join(str(x) for x in row) + "\n")
    tmp.replace(work / "gene_hits.tsv")
    return acc, "ok"


def main():
    listing, data_dir, profile_dir, workers = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    with open(listing, newline="") as fh:
        accs = sorted({row["accession"] for row in csv.DictReader(fh, delimiter="\t")})
    bad = 0
    with ProcessPoolExecutor(workers) as ex:
        jobs = [(a, data_dir, profile_dir) for a in accs]
        for n, (acc, status) in enumerate(ex.map(find_one, jobs, chunksize=4), 1):
            if status != "ok":
                bad += 1
                print("  FAILED", acc, status, flush=True)
            if n % 200 == 0:
                print(f"  {n} of {len(accs)}", file=sys.stderr, flush=True)
    print(f"done: {len(accs) - bad} of {len(accs)} genomes searched")


if __name__ == "__main__":
    main()
