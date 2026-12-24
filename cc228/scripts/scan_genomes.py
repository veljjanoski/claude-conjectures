"""Predict genes and list every simple sequence repeat in each genome.

For every accession in LIST.tsv this reads DATA_DIR/genomes/<acc>/*_genomic.fna.gz
and writes into DATA_DIR/work/<acc>/:

    genes.tsv.gz     one row per predicted gene (pyrodigal, translation table 11)
    proteins.faa.gz  the predicted proteins, named <contig>|<gene number>
    repeats.tsv      one row per repeat of at least 15 letters (see ssr.py)

Nothing here depends on where the nuclease gene is; that is added later by
collect.py. Resumable: a genome with a finished repeats.tsv is skipped.

Usage:
    python -I scan_genomes.py LIST.tsv DATA_DIR WORKERS
"""
import csv
import gzip
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ssr  # noqa: E402

MIN_LEN = 15            # shortest repeat listed (the page's exploratory reading)
FLANK = 60              # letters of 5' flank kept for the shuffled controls
SITE_WINDOW = 7         # letters before the run that can hold a half-site (gap 0-3)
REPEAT_COLUMNS = ["contig", "contig_len", "start", "end", "length", "period", "unit",
                  "class", "orientation", "sites", "flank5", "run_head",
                  "coding", "gene", "gene_strand", "sense", "frame",
                  "sites_opp", "flank5_opp", "run_head_opp"]


def read_fasta(path):
    """List of (name, upper-case sequence). Anything but ACGT becomes N."""
    out, name, parts = [], None, []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(parts)))
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        out.append((name, "".join(parts)))
    table = {c: "N" for c in range(256)}
    for c in "ACGT":
        table[ord(c)] = c
        table[ord(c.lower())] = c
    table = "".join(table[c] for c in range(256))
    return [(n, s.translate(table)) for n, s in out]


def predict_genes(contigs):
    """pyrodigal on a list of (name, seq). Returns {name: [gene, ...]} where a
    gene is (begin, end, strand, partial_begin, partial_end, protein); begin
    and end are 1-based inclusive, begin < end."""
    import pyrodigal
    total = sum(len(s) for _, s in contigs)
    if total >= 100000:
        finder = pyrodigal.GeneFinder(meta=False, closed=False)
        finder.train(*[s.encode() for _, s in contigs], translation_table=11)
    else:
        finder = pyrodigal.GeneFinder(meta=True, closed=False)
    out = {}
    for name, seq in contigs:
        genes = []
        for g in finder.find_genes(seq.encode()):
            genes.append((g.begin, g.end, g.strand, int(g.partial_begin), int(g.partial_end),
                          g.translate().rstrip("*")))
        out[name] = genes
    return out


def coding_status(genes, start, end, orientation):
    """Where a repeat lies relative to predicted genes.

    The region tested is the run plus the SITE_WINDOW letters on its 5' side
    (in the run's orientation). Returns (status, gene number, gene strand,
    sense, frame): status is "coding" when the region lies inside one gene,
    "noncoding" when it touches none, "partial" otherwise. The gene reported is
    the one sharing most letters with the run. sense is 1 when the run's
    orientation is the gene's coding strand; frame is then the position within
    its codon (0, 1 or 2) of the first letter of the oriented run."""
    if orientation == "-":
        lo, hi = start, end + SITE_WINDOW
    else:
        lo, hi = start - SITE_WINDOW, end
    best, best_ov, touching, inside = None, 0, 0, False
    for i, (b, e, strand, *_rest) in enumerate(genes):
        g0, g1 = b - 1, e                           # 0-based half-open
        if g1 <= lo or g0 >= hi:
            continue
        touching += 1
        if g0 <= lo and hi <= g1:
            inside = True
        ov = min(end, g1) - max(start, g0)
        if ov > best_ov:
            best, best_ov = i, ov
    if touching == 0:
        return "noncoding", "", "", "", ""
    status = "coding" if inside and touching >= 1 and best is not None else "partial"
    if best is None:
        return "partial", "", "", "", ""
    b, e, strand = genes[best][:3]
    gstrand = "+" if strand == 1 else "-"
    sense = int(orientation in (gstrand, "b"))
    frame = ""
    if sense:
        frame = (start - (b - 1)) % 3 if strand == 1 else (e - end) % 3
    return status, best + 1, gstrand, sense, frame


def scan_one(job):
    acc, data_dir = job
    data_dir = Path(data_dir)
    out = data_dir / "work" / acc
    done = out / "repeats.tsv"
    if done.exists() and (out / "contigs.tsv").exists():
        return acc, "cached"
    files = sorted((data_dir / "genomes" / acc).glob("*_genomic.fna.gz"))
    if len(files) != 1:
        return acc, "no-sequence-file"
    contigs = read_fasta(files[0])
    genes = predict_genes(contigs)
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(out / "genes.tsv.gz", "wt", newline="\n") as fh, \
            gzip.open(out / "proteins.faa.gz", "wt", newline="\n") as fa:
        fh.write("contig\tgene\tbegin\tend\tstrand\tpartial_begin\tpartial_end\taa\n")
        for name, _ in contigs:
            for i, (b, e, strand, pb, pe, prot) in enumerate(genes[name], 1):
                fh.write(f"{name}\t{i}\t{b}\t{e}\t{'+' if strand == 1 else '-'}\t{pb}\t{pe}\t{len(prot)}\n")
                fa.write(f">{name}|{i}\n{prot}\n")
    with open(out / "contigs.tsv", "w", newline="\n") as fh:
        fh.write("contig\tlength\n")
        for name, seq in contigs:
            fh.write(f"{name}\t{len(seq)}\n")
    tmp = out / "repeats.tsv.part"
    with open(tmp, "w", newline="\n") as fh:
        fh.write("\t".join(REPEAT_COLUMNS) + "\n")
        for name, seq in contigs:
            for start, end, period, unit in ssr.find_repeats(seq, min_len=MIN_LEN):
                cls, orientation = ssr.canonical(unit)
                flank5, run = ssr.oriented(seq, start, end, orientation, FLANK)
                sites = ssr.encode_sites(ssr.half_sites(flank5, run))
                status = coding_status(genes[name], start, end, orientation)
                # the same run read on the other strand (used when a repeat of
                # any unit is scored at both ends, as in the page's group tests)
                other = "+" if orientation == "-" else "-"
                flank5o, runo = ssr.oriented(seq, start, end, other, FLANK)
                sites_o = ssr.encode_sites(ssr.half_sites(flank5o, runo))
                row = [name, len(seq), start, end, end - start, period, unit, cls, orientation,
                       sites, flank5 or ".", run[:12], *status,
                       sites_o, flank5o or ".", runo[:12]]
                fh.write("\t".join(str(x) for x in row) + "\n")
    tmp.replace(done)
    return acc, "ok"


def main():
    listing, data_dir, workers = sys.argv[1], sys.argv[2], int(sys.argv[3])
    with open(listing, newline="") as fh:
        accs = sorted({row["accession"] for row in csv.DictReader(fh, delimiter="\t")})
    jobs = [(a, data_dir) for a in accs]
    bad = 0
    with ProcessPoolExecutor(workers) as ex:
        for n, (acc, status) in enumerate(ex.map(scan_one, jobs, chunksize=1), 1):
            if status not in ("ok", "cached"):
                bad += 1
                print("  FAILED", acc, status, flush=True)
            if n % 200 == 0:
                print(f"  {n} of {len(jobs)}", file=sys.stderr, flush=True)
    print(f"done: {len(jobs) - bad} of {len(jobs)} genomes scanned")


if __name__ == "__main__":
    main()
