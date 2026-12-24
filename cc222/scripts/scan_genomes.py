"""Scan genomes for hairpins whose two flanks hit the same reference protein.

For every genome of LIST.tsv this finds the hairpins (hairpin.py), searches
the 600 letters on each side against the reference proteins, and writes one
file per genome into OUT_DIR:

    <accession>.tsv   one line per hairpin ("H" lines) followed by the single
                      flank hits that reach it ("S" lines) and its pairs of
                      flank hits ("P" lines), see inserts.py

Nothing is decided here: the cuts on stem length, G-C content, bit score and
insert length are applied afterwards by call_loci.py, so the method variants
need no second search. Only the loosest limits are applied here, to keep the
search small: stem >= MIN_STEM pairs, at least MIN_GC_FRAC of them G-C, and
hairpin span <= MAX_SPAN.

Genomes are searched BATCH at a time (one search for all their flanks).
Resumable: a genome whose output file exists is skipped.

Usage:
    python -I scan_genomes.py LIST.tsv DATA_DIR QUERIES.faa OUT_DIR WORKERS
        [tool=phmmer|tblastn] [tblastn=PATH] [min_stem=9] [min_gc=0.5]
        [max_span=60] [flank=600] [role=...] [batch=25] [decoy=N] [evalue=10] [searchsp=1000000]

decoy=N (N > 0) is a control: each hairpin is replaced by a stretch of the
same length at a random place on the same contig (random draw number N).
"""
import csv
import os
import random
import sys
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import hairpin  # noqa: E402
import inserts  # noqa: E402

OPT = {"tool": "phmmer", "tblastn": "tblastn", "min_stem": "9", "min_gc": "0.5",
       "max_span": "60", "flank": "600", "role": "", "batch": "25", "decoy": "0", "evalue": "10", "searchsp": "1000000"}
STATE = {}
MIN_BITS_KEPT = 10.0       # weaker hits are not written
MAX_ABS_INSERT_KEPT = 400  # pairs further from "no extra DNA" than this are not written
NEAR = 30                  # single hits this close to the hairpin are written too ("S" lines)


def genome_path(data_dir, acc):
    files = sorted((Path(data_dir) / "genomes" / acc).glob("*_genomic.fna.gz"))
    return files[0] if files else None


def read_proteins(path):
    return [(n, s) for n, s in hairpin.read_fasta(path)]


def init(data_dir, queries, out_dir, opt):
    STATE.update(data_dir=data_dir, queries=queries, out_dir=Path(out_dir), opt=opt,
                 proteins=read_proteins(queries))


def prepare(acc):
    """Hairpins and flanks of one genome, or None when it has no file."""
    opt = STATE["opt"]
    path = genome_path(STATE["data_dir"], acc)
    if path is None:
        return None
    min_stem, max_span, flank = int(opt["min_stem"]), int(opt["max_span"]), int(opt["flank"])
    min_gc = float(opt["min_gc"])
    decoy = int(opt["decoy"])
    rng = random.Random(f"{acc}:{decoy}")
    cands, flank_seqs = [], []
    n_contigs = total = 0
    for name, seq in hairpin.read_fasta(path):
        n_contigs += 1
        total += len(seq)
        for a, b, stem, gc in hairpin.find_hairpins(seq, min_stem=min_stem, max_span=max_span):
            if gc < min_gc * stem:
                continue
            if decoy:
                # control: a stretch of the same length at a random place on the
                # same contig stands in for the hairpin (stem and gc are kept, so
                # that the same cuts apply afterwards)
                span = b - a + 1
                a = rng.randrange(0, len(seq) - span + 1)
                b = a + span - 1
            left, lo, right, ro = inserts.flanks_of(seq, a, b, flank)
            cands.append((name, len(seq), a, b, stem, gc, seq[a:b + 1], lo, ro, len(left), len(right)))
            flank_seqs.extend((left, right))
    return n_contigs, total, cands, flank_seqs


def write_scan(acc, n_contigs, total, cands, hits):
    """hits: Hit list with flank indexes 2*i (left) and 2*i+1 (right) of candidate i."""
    opt, dest = STATE["opt"], STATE["out_dir"] / f"{acc}.tsv"
    by_flank = {}
    for h in hits:
        by_flank.setdefault(h.flank, []).append(h)
    tmp = dest.with_suffix(".part")
    with open(tmp, "w", newline="\n") as fh:
        fh.write(f"#genome\t{acc}\tcontigs={n_contigs}\tletters={total}\ttool={opt['tool']}\t"
                 f"evalue={opt['evalue'] if opt['tool'] == 'tblastn' else 'na'}\t"
                 f"searchsp={opt['searchsp'] if opt['tool'] == 'tblastn' else 'na'}\tdecoy={opt['decoy']}\n")
        for ci, c in enumerate(cands):
            name, clen, a, b, stem, gc, hp, lo, ro, llen, rlen = c
            lh, rh = by_flank.get(2 * ci, []), by_flank.get(2 * ci + 1, [])
            best_l = max((h.bits for h in lh), default=0.0)
            best_r = max((h.bits for h in rh), default=0.0)
            fh.write("\t".join(map(str, ("H", name, clen, a, b, stem, gc, llen, rlen,
                                         f"{best_l:.1f}", f"{best_r:.1f}", hp))) + "\n")
            # hits that end (left flank) or start (right flank) within
            # NEAR letters of the hairpin, whether or not they have a partner
            for side, hs, flen in (("L", lh, llen), ("R", rh, rlen)):
                for h in sorted(hs):
                    dist = flen - 1 - h.s_to if side == "L" else h.s_from
                    if dist <= NEAR and h.bits >= MIN_BITS_KEPT:
                        fh.write("\t".join(map(str, ("S", side, h.prot, h.strand, f"{h.bits:.1f}",
                                                     h.q_from, h.q_to, dist))) + "\n")
            pairs = sorted(inserts.pair_hits(lh, rh, lo, ro))
            for p in pairs:
                if abs(p.insert) > MAX_ABS_INSERT_KEPT:
                    continue
                fh.write("\t".join(map(str, ("P", p.prot, p.strand, f"{p.bits_l:.1f}", f"{p.bits_r:.1f}",
                                             p.q_l_from, p.q_l_to, p.q_r_from, p.q_r_to,
                                             p.g_l_end, p.g_r_start, p.gap_dna, p.gap_aa, p.insert))) + "\n")
    tmp.replace(dest)


def scan_batch(accs):
    """Scan a batch of genomes with one search. Returns [(accession, status)]."""
    opt, out_dir = STATE["opt"], STATE["out_dir"]
    status, todo = [], []
    for acc in accs:
        if (out_dir / f"{acc}.tsv").exists():
            status.append((acc, "cached"))
            continue
        prep = prepare(acc)
        if prep is None:
            status.append((acc, "no-file"))
        else:
            todo.append((acc, prep))
    if not todo:
        return status
    all_flanks, starts = [], []
    for acc, (_, _, _, flank_seqs) in todo:
        starts.append(len(all_flanks))
        all_flanks.extend(flank_seqs)
    if opt["tool"] == "tblastn":
        hits = inserts.search_tblastn(opt["tblastn"], STATE["queries"], all_flanks,
                                      out_dir / "tmp", min_bits=MIN_BITS_KEPT, tag=todo[0][0],
                                      evalue=opt["evalue"], searchsp=opt["searchsp"])
    else:
        hits = inserts.search_phmmer(STATE["proteins"], all_flanks, cpus=1, min_bits=MIN_BITS_KEPT)
    ends = starts[1:] + [len(all_flanks)]
    per = [[] for _ in todo]
    import bisect
    for h in hits:
        k = bisect.bisect_right(starts, h.flank) - 1
        per[k].append(h._replace(flank=h.flank - starts[k]))
    for (acc, (n_contigs, total, cands, _)), hs in zip(todo, per):
        write_scan(acc, n_contigs, total, cands, hs)
        status.append((acc, "ok"))
    return status


def main():
    listing, data_dir, queries, out_dir, workers = sys.argv[1:6]
    opt = dict(OPT)
    for arg in sys.argv[6:]:
        k, v = arg.split("=", 1)
        if k not in opt:
            sys.exit(f"unknown option {k}")
        opt[k] = v
    if not Path(queries).is_file():
        # checked here: a worker that fails while it starts is started again without end
        sys.exit(f"no such file: {queries}")
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    with open(listing, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    accs = [r["accession"] for r in rows if not opt["role"] or r.get("role") in opt["role"].split(",")]
    size = int(opt["batch"])
    batches = [accs[i:i + size] for i in range(0, len(accs), size)]
    done = bad = 0
    with Pool(int(workers), initializer=init, initargs=(data_dir, queries, out_dir, opt)) as pool:
        for result in pool.imap_unordered(scan_batch, batches):
            for acc, status in result:
                done += 1
                if status not in ("ok", "cached"):
                    bad += 1
                    print(f"  {acc}: {status}", flush=True)
            print(f"  {done} of {len(accs)}", file=sys.stderr, flush=True)
    print(f"done: {done - bad} of {len(accs)} genomes scanned")


if __name__ == "__main__":
    main()
