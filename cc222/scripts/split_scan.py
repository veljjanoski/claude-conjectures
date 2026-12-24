"""Search many genomes for inserts in chosen genes WITHOUT asking for a hairpin.

This is a second way of finding inserts, used to see what the hairpin rule of
the main search (hairpin.py) leaves out. The chosen reference proteins are
searched against whole genomes with tblastn, with the same settings as the
main search (E-value 10, search space fixed at 1,000,000 so that the result
does not depend on how many genomes are searched together), except that
alignments may hold no gaps (`-ungapped`): against a whole genome a gapped
alignment runs straight across an insert, in frame or out of it, and the
gene then shows as one piece. An insert is called where two hits to the same
protein

  - lie on the same contig and strand, in protein order,
  - score at least MIN_BITS each,
  - are at most MAX_GAP_AA amino acids apart (or overlapping) in the protein,
  - and have MIN_INSERT..MAX_INSERT more letters of DNA between them than the
    protein accounts for.

Every such pair of hits is written, so one place can have several lines
(the same insert seen through different pairs of hits). summary.py applies
the cuts on score and length first and then counts each place once.

For each line the table gives the longest stem of a G-C-rich hairpin that
hairpin.py finds in the stretch between the hits (with 15 letters on each
side; 0 when there is none), so that the calls can be split into those the
main search could see and the rest.

Usage:
    python -I split_scan.py LIST.tsv DATA_DIR QUERIES.faa GENE[,GENE...] TBLASTN OUT.tsv [WORKERS]
"""
import csv
import gzip
import subprocess
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import hairpin  # noqa: E402
import inserts  # noqa: E402

MIN_BITS = 20.0
MAX_GAP_AA = 10
MIN_INSERT, MAX_INSERT = 20, 130
BATCH = 20
PAD = 15


def calls_in(hits, contigs):
    """hits: (protein, contig, bits, q_from, q_to, s_from, s_to) -> list of calls."""
    by = defaultdict(list)
    for prot, contig, bits, qs, qe, ss, se in hits:
        if bits >= MIN_BITS:
            by[(prot, contig, 1 if se > ss else -1)].append((bits, qs, qe, ss, se))
    out = []
    for (prot, contig, strand), hs in sorted(by.items()):
        for a in hs:
            for b in hs:
                if a[1] >= b[1]:
                    continue
                gap_aa = b[1] - a[2] - 1
                gap_dna = (b[3] - a[4] - 1) if strand == 1 else (a[4] - b[3] - 1)
                extra = gap_dna - 3 * gap_aa
                if abs(gap_aa) > MAX_GAP_AA or not MIN_INSERT <= extra <= MAX_INSERT:
                    continue
                # the stretch between the two hits, 0-based, on the contig's own strand
                lo, hi = (a[4], b[3] - 1) if strand == 1 else (b[3], a[4] - 1)
                seq = contigs[contig]
                if extra % 3:
                    frame = "shift"
                else:
                    # where the two hits overlap in the protein, the extra DNA
                    # reaches into them: look for a stop there as well
                    over = 3 * max(0, -gap_aa)
                    between = seq[max(lo - over, 0):max(hi + over, lo - over)]
                    coding = between if strand == 1 else hairpin.revcomp(between)
                    frame = "stop" if "*" in inserts.translate(coding) else "open"
                w0 = max(0, min(lo, hi) - PAD)
                region = seq[w0:max(lo, hi) + PAD]
                # hairpins as in the main search: (start, end, stem, G-C pairs), G-C pairs at least half
                hps = [h for h in hairpin.find_hairpins(region) if 2 * h[3] >= h[2]]
                stem = max(hps, key=lambda h: (h[2], h[3]), default=None)
                out.append((contig, prot, strand, extra, gap_aa, f"{a[0]:.1f}", f"{b[0]:.1f}", lo, hi, frame,
                            stem[2] if stem else 0, stem[3] if stem else 0, region))
    return out


def run_batch(args):
    tblastn, queries, batch = args
    with tempfile.TemporaryDirectory() as tmp:
        fna = Path(tmp) / "batch.fna"
        contigs = {}
        with open(fna, "w") as fh:
            for i, (acc, path) in enumerate(batch):
                for name, seq in hairpin.read_fasta(path):
                    contigs[(i, name)] = seq
                    fh.write(f">{i}|{name}\n{seq}\n")
        res = subprocess.run([tblastn, "-query", queries, "-subject", str(fna), "-db_gencode", "11",
                              "-evalue", "10", "-searchsp", "1000000", "-max_target_seqs", "1000000",
                              "-ungapped", "-comp_based_stats", "F",
                              "-outfmt", "6 qseqid sseqid bitscore qstart qend sstart send"],
                             capture_output=True, text=True, check=True)
    per = defaultdict(list)
    for line in res.stdout.splitlines():
        q, s, bits, qs, qe, ss, se = line.split("\t")
        i, name = s.split("|", 1)
        per[int(i)].append((q, name, float(bits), int(qs), int(qe), int(ss), int(se)))
    rows = []
    for i, (acc, _) in enumerate(batch):
        mine = {name: seq for (j, name), seq in contigs.items() if j == i}
        for c in calls_in(per.get(i, []), mine):
            rows.append((acc,) + c)
    return [acc for acc, _ in batch], rows


def main():
    listing, data_dir, queries, genes, tblastn, out = sys.argv[1:7]
    workers = int(sys.argv[7]) if len(sys.argv) > 7 else 1
    tblastn = inserts.exe_path(tblastn)
    genes = set(genes.split(","))
    with open(listing, newline="", encoding="utf-8") as fh:
        accs = [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
    todo = []
    for acc in accs:
        files = sorted((Path(data_dir) / "genomes" / acc).glob("*_genomic.fna.gz"))
        if files:
            todo.append((acc, files[0]))
    with tempfile.TemporaryDirectory() as tmp:
        q = Path(tmp) / "queries.faa"
        with open(queries) as fh, open(q, "w") as dst:
            for block in fh.read().split(">")[1:]:
                if block.split()[0] in genes:
                    dst.write(">" + block)
        batches = [(tblastn, str(q), todo[i:i + BATCH]) for i in range(0, len(todo), BATCH)]
        done, rows = [], []
        with ProcessPoolExecutor(workers) as pool:
            for n, (accs_done, rs) in enumerate(pool.map(run_batch, batches), 1):
                done += accs_done
                rows += rs
                if n % 10 == 0:
                    print(f"  {len(done)} of {len(todo)}", file=sys.stderr, flush=True)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="\n", encoding="utf-8") as fh:
        fh.write(f"#genomes_searched\t{len(done)}\n")
        fh.write("genome\tcontig\tgene\tstrand\tinsert\tgap_aa\tbits_first\tbits_second\tbetween_start\t"
                 "between_end\tframe\tlongest_stem\tgc_pairs\tsequence\n")
        for r in sorted(rows):
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{len(done)} genomes; {len(rows)} calls in {len({r[0] for r in rows})} genomes")


if __name__ == "__main__":
    main()
