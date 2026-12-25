"""Compare GUN4-type gene ends between genomes of the same species.

Reads DATA_DIR/scan/<acc>.json for every genome in LIST.tsv (columns accession, species),
cuts each locus to a comparison window (800 letters before the end of the signature, the rest
of the gene, 900 letters after the stop codon), merges identical windows of a species into
"haplotypes", and lays every pair of haplotypes that share enough words side by side.
GUN4-type loci and control loci (ends of other genes) are handled apart.

Writes into OUT_DIR:
  loci.jsonl    one line per locus (scan fields without the sequence, plus species, hap id,
                and the positions of the two anchors inside its window); kind "gun4" or "control"
  haps.jsonl    one line per haplotype: its sequence and the two anchor positions
  pairs.jsonl   one line per compared haplotype pair of a species: the two hap ids, the
                anchors, and the stored comparison (see pairs.compare)

No rule is applied here; summary.py does that, so cut-offs can be varied without re-running.

Usage:
    python -I compare_loci.py LIST.tsv DATA_DIR OUT_DIR [workers=6]
"""
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pairs as P  # noqa: E402

LEFT, RIGHT = 800, 900
SEED = 16
MIN_SHARED_SEEDS = 20
MIN_MATCHED = 600


def cut(locus):
    """Comparison window of a locus: (sequence, signature-end position, after-stop position)."""
    after = locus["left_avail"] + (locus["stop"] + 3 - locus["sig_end"])
    w0 = max(0, locus["left_avail"] - LEFT)
    w1 = min(len(locus["window"]), after + RIGHT)
    return locus["window"][w0:w1], locus["left_avail"] - w0, after - w0


def species_job(args):
    species, accs, data_dir = args
    loci, haps = [], {}
    for acc in accs:
        with open(Path(data_dir) / "scan" / f"{acc}.json", encoding="utf-8") as fh:
            scan = json.load(fh)
        for kind in ("loci", "controls"):
            for n, locus in enumerate(scan[kind]):
                row = {k: v for k, v in locus.items() if k != "window"}
                row.update(accession=acc, locus=n, species=species, hap=None)
                if locus["window"] is not None:
                    seq, sig, after = cut(locus)
                    key = (locus["kind"], seq, sig, after)
                    if key not in haps:
                        haps[key] = len(haps)
                    row.update(hap=haps[key], hap_sig=sig, hap_after=after, hap_len=len(seq))
                loci.append(row)
    order = sorted(haps, key=haps.get)
    # words of every haplotype; a pair is compared when one's sampled words are found in the other
    index = {}
    for h, (kind, seq, _, _) in enumerate(order):
        for i in range(len(seq) - SEED + 1):
            index.setdefault((kind, seq[i:i + SEED]), set()).add(h)
    todo = set()
    for h, (kind, seq, _, _) in enumerate(order):
        counts = {}
        for i in range(0, len(seq) - SEED + 1, SEED):
            for other in index.get((kind, seq[i:i + SEED]), ()):
                if other != h:
                    counts[other] = counts.get(other, 0) + 1
        for other, c in counts.items():
            if c >= MIN_SHARED_SEEDS:
                todo.add((min(h, other), max(h, other)))
    out = []
    for a, b in sorted(todo):
        (kind, sa, siga, aftera), (_, sb, sigb, afterb) = order[a], order[b]
        rec = P.compare(sa, sb)
        if rec is not None and rec["matched"] >= MIN_MATCHED:
            out.append(dict(species=species, kind=kind, a=a, b=b, anchors=[siga, aftera, sigb, afterb], rec=rec))
    hap_rows = [dict(species=species, hap=h, kind=k[0], seq=k[1], sig=k[2], after=k[3]) for h, k in enumerate(order)]
    return species, loci, out, hap_rows


def main():
    listing, data_dir, out_dir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    workers = 6
    for a in sys.argv[4:]:
        if a.startswith("workers="):
            workers = int(a.split("=")[1])
    by_species = {}
    with open(listing, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            by_species.setdefault(r["species"], []).append(r["accession"])
    missing = [a for accs in by_species.values() for a in accs
               if not (Path(data_dir) / "scan" / f"{a}.json").exists()]
    if missing:
        sys.exit(f"{len(missing)} genomes have no scan file (first: {missing[0]}); run scan_genomes.py first")
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = [(s, sorted(accs), data_dir) for s, accs in sorted(by_species.items())]
    jobs.sort(key=lambda j: -len(j[1]))             # big species first
    results = {}
    with ProcessPoolExecutor(workers) as ex:
        for species, loci, prs, hap_rows in ex.map(species_job, jobs):
            results[species] = (loci, prs, hap_rows)
    n_loci = n_pairs = 0
    with open(out_dir / "loci.jsonl", "w", encoding="utf-8", newline="\n") as fl, \
            open(out_dir / "pairs.jsonl", "w", encoding="utf-8", newline="\n") as fp, \
            open(out_dir / "haps.jsonl", "w", encoding="utf-8", newline="\n") as fh:
        for species in sorted(results):
            loci, prs, hap_rows = results[species]
            for row in loci:
                fl.write(json.dumps(row) + "\n")
            for row in prs:
                fp.write(json.dumps(row) + "\n")
            for row in hap_rows:
                fh.write(json.dumps(row) + "\n")
            n_loci += len(loci)
            n_pairs += len(prs)
    print(f"{len(results)} species, {n_loci} loci, {n_pairs} haplotype pairs compared")


if __name__ == "__main__":
    main()
