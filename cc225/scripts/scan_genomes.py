"""Scan every genome of a listing once and keep what the later steps need.

For each genome (DATA_DIR/genomes/<accession>/*_genomic.fna.gz):
  * every place where one of the page's five 16-letter sequences matches with
    at most 3 mismatches on either strand (repeats.raw_sites), with the two
    letters after it and 330 letters of sequence on each side;
  * genes predicted with pyrodigal (trained on the genome itself; "meta" mode
    for genomes under 100,000 letters);
  * hits of four Pfam profiles (Resolvase PF00239, HTH_7 PF02796, Recombinase
    PF07508, Zn_ribbon_recom PF13408) among the predicted proteins, E <= 1e-3;
  * for each gene with a Resolvase hit: the protein and 400 letters upstream;
  * for 20 other genes picked at random (seeded by the accession): 400 letters
    upstream, as random-place controls.

One file per genome, DATA_DIR/scan/<accession>.json.gz. Finished genomes are
skipped, so the run can be stopped and restarted.

Usage:
    python -I scan_genomes.py LIST.tsv DATA_DIR [workers=6]
"""
import csv
import gzip
import json
import random
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import repeats as R

PFAM = ("PF00239", "PF02796", "PF07508", "PF13408")
FLANK = 330
UPSTREAM = 400
N_CONTROL_GENES = 20
MAX_WORKERS = 6


def read_fasta_gz(path):
    contigs, name, parts = [], None, []
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    contigs.append((name, "".join(parts).upper()))
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        contigs.append((name, "".join(parts).upper()))
    return contigs


def _text(x):
    """pyhmmer gives names as bytes in older versions and as str in newer ones."""
    return x.decode() if isinstance(x, bytes) else x


def window(seq, start, end):
    """seq[start:end] with the part outside the contig left out (may be shorter)."""
    return seq[max(0, start):max(0, end)]


def upstream_of(seq, start, end, strand, n):
    """n letters before the gene's first letter, on the coding strand (5'->3')."""
    if strand == "+":
        return window(seq, start - n, start)
    return R.revcomp(window(seq, end, end + n))


def _named_sequence(pyhmmer, i, protein):
    try:
        return pyhmmer.easel.TextSequence(name=str(i), sequence=protein)
    except TypeError:
        return pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=protein)


def scan_one(args):
    """Never raises: a genome that cannot be read or scanned is reported and skipped."""
    try:
        return _scan_one(args)
    except Exception as e:                      # corrupt download, gene finder failure, ...
        return args[0], f"error: {type(e).__name__}: {e}"


def _scan_one(args):
    acc, data_dir = args
    import pyhmmer
    import pyrodigal
    data_dir = Path(data_dir)
    out = data_dir / "scan" / f"{acc}.json.gz"
    if out.exists():
        return acc, "cached"
    files = sorted((data_dir / "genomes" / acc).glob("*_genomic.fna.gz"))
    if len(files) != 1:
        return acc, f"error: {len(files)} sequence files"
    contigs = read_fasta_gz(files[0])
    total = sum(len(s) for _, s in contigs)

    # 1. repeats
    sites = []
    for ci, (_, seq) in enumerate(contigs):
        for start, strand, vi, mm, tail in R.raw_sites(seq, 3):
            if strand == "+":
                up, foot, down = window(seq, start - FLANK, start), seq[start:start + 18], window(seq, start + 18, start + 18 + FLANK)
            else:
                up = R.revcomp(window(seq, start + 18, start + 18 + FLANK))
                foot = R.revcomp(seq[start:start + 18])
                down = R.revcomp(window(seq, start - FLANK, start))
            sites.append([ci, start, strand, vi, mm, tail, up, foot, down])

    # 2. genes
    if total >= 100_000:
        finder = pyrodigal.GeneFinder()
        finder.train(*(s.encode() for _, s in contigs))
        mode = "single"
    else:
        finder = pyrodigal.GeneFinder(meta=True)
        mode = "meta"
    genes, proteins = [], []
    for ci, (_, seq) in enumerate(contigs):
        for g in finder.find_genes(seq.encode()):
            genes.append([ci, g.begin - 1, g.end, "+" if g.strand == 1 else "-",
                          int(g.partial_begin), int(g.partial_end), g.start_type])
            proteins.append(g.translate().rstrip("*"))

    # 3. profiles
    alphabet = pyhmmer.easel.Alphabet.amino()
    hmms = []
    for p in PFAM:
        with pyhmmer.plan7.HMMFile(str(data_dir / "pfam" / f"{p}.hmm")) as hf:
            hmms.append(hf.read())
    block = pyhmmer.easel.DigitalSequenceBlock(alphabet, [
        _named_sequence(pyhmmer, i, p).digitize(alphabet)
        for i, p in enumerate(proteins) if p])
    hits = []
    if len(block):
        for top in pyhmmer.hmmsearch(hmms, block, cpus=1, E=1e-3, domE=1e-3):
            pf = _text(top.query.accession).split(".")[0]
            for hit in top:
                gi = int(_text(hit.name))
                for dom in hit.domains:
                    if dom.i_evalue > 1e-3:
                        continue
                    a = dom.alignment
                    hits.append([gi, pf, round(hit.score, 1), round(dom.score, 1),
                                 a.hmm_from, a.hmm_to, a.target_from, a.target_to])
    hits.sort()

    # 4. sequences kept for genes with a Resolvase hit, and for random control genes
    res_genes = sorted({h[0] for h in hits if h[1] == "PF00239"})
    kept = {}
    for gi in res_genes:
        ci, s, e, strand = genes[gi][:4]
        kept[gi] = {"protein": proteins[gi], "up": upstream_of(contigs[ci][1], s, e, strand, UPSTREAM)}
    rng = random.Random("cc225:control-genes:" + acc)
    others = [i for i in range(len(genes)) if i not in kept]
    control = {}
    for gi in sorted(rng.sample(others, min(N_CONTROL_GENES, len(others)))):
        ci, s, e, strand = genes[gi][:4]
        control[gi] = upstream_of(contigs[ci][1], s, e, strand, UPSTREAM)

    record = {
        "accession": acc, "file": files[0].name, "gene_mode": mode, "total_length": total,
        "contigs": [[n, len(s)] for n, s in contigs],
        "sites": sites, "genes": genes, "hits": hits,
        "resolvase_genes": {str(k): v for k, v in kept.items()},
        "control_upstream": {str(k): v for k, v in control.items()},
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".part")
    with gzip.open(tmp, "wt", encoding="ascii", compresslevel=5) as fh:
        json.dump(record, fh, separators=(",", ":"))
    tmp.replace(out)
    return acc, "ok"


def main():
    listing, data_dir = sys.argv[1], sys.argv[2]
    workers = MAX_WORKERS
    for a in sys.argv[3:]:
        if a.startswith("workers="):
            workers = min(MAX_WORKERS, int(a.split("=")[1]))
    for p in PFAM:
        if not (Path(data_dir) / "pfam" / f"{p}.hmm").exists():
            sys.exit(f"missing profile {p}: run fetch_pfam.py first")
    with open(listing, newline="", encoding="utf-8") as fh:
        accs = sorted({row["accession"] for row in csv.DictReader(fh, delimiter="\t")})
    missing = [a for a in accs if not list((Path(data_dir) / "genomes" / a).glob("*_genomic.fna.gz"))]
    if missing:
        print(f"{len(missing)} genomes not downloaded (skipped), e.g. {missing[:3]}", file=sys.stderr)
    todo = [(a, data_dir) for a in accs if a not in set(missing)]
    bad = 0
    with Pool(workers) as pool:
        for n, (acc, status) in enumerate(pool.imap_unordered(scan_one, todo), 1):
            if status.startswith("error"):
                bad += 1
                print(acc, status, file=sys.stderr)
            if n % 250 == 0:
                print(f"  {n} of {len(todo)}", file=sys.stderr, flush=True)
    print(f"scanned {len(todo) - bad} of {len(accs)} genomes; {bad} errors; {len(missing)} not downloaded")


if __name__ == "__main__":
    main()
