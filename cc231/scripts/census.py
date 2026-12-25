"""Count gene ends, motif copies and their neighbours over all scanned genomes.

Reads DATA_DIR/scan/<acc>.json for the genomes of LIST.tsv and writes
  OUT_DIR/census.tsv          one line per count
  OUT_DIR/census_by_order.tsv GUN4-type gene ends, motif copies and Y1 states per GTDB order

Usage:
    python -I census.py LIST.tsv DATA_DIR OUT_DIR
"""
import collections
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rules as R  # noqa: E402

RT_GA = 29.6      # Pfam gathering cut-off of PF00078 (RVT_1)


def near(hits, pos, flank, min_score):
    """Any profile hit of at least min_score bits whose reading frame lies within `flank`
    letters of the 16-letter motif copy at `pos`."""
    return any(h["score"] >= min_score and h["orf_end"] >= pos - flank and h["orf_start"] <= pos + 16 + flank
               for h in hits)


def main():
    listing, data_dir, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    with open(listing, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    c = collections.Counter()
    by_order = collections.defaultdict(collections.Counter)
    for r in rows:
        path = data_dir / "scan" / f"{r['accession']}.json"
        if not path.exists():
            c["genomes without a scan"] += 1
            continue
        with open(path, encoding="utf-8") as fh:
            scan = json.load(fh)
        o = by_order[r.get("order", "")]
        c["genomes scanned"] += 1
        o["genomes"] += 1
        c["letters scanned"] += scan["total_len"]
        c["signature matches (six reading frames)"] += scan["signature_matches"]
        c["gene ends with a signature match (one per stop codon, or frame leaving the contig)"] += len(scan["loci"])
        ends = 0
        for l in scan["loci"]:
            if l["stop"] is None:
                c["gene ends whose frame runs off the contig"] += 1
                continue
            if not R.is_gun4(l):
                c["gene ends without the GUN4 profile"] += 1
                continue
            ends += 1
            c["signature matches inside GUN4-type gene ends"] += l["n_signatures"]
            state, motif, tail = R.y1_state(l), R.has_motif(l), R.has_tail(l)
            c[f"GUN4-type gene ends, Y1 {state}"] += 1
            o[f"y1_{state}"] += 1
            if motif:
                c["GUN4-type gene ends with a motif copy after the stop"] += 1
                c[f"GUN4-type gene ends with a motif copy, Y1 {state}"] += 1
            if tail:
                c["GUN4-type gene ends with the conserved tail"] += 1
                if state == "none" and not motif:
                    c["GUN4-type gene ends with the conserved tail, no Y1, no motif"] += 1
            if l["left_avail"] < 1000 or l["right_avail"] < 2000:
                c["GUN4-type gene ends within 1,000/2,000 letters of a contig end"] += 1
        c["GUN4-type gene ends (signature + stop + GUN4 profile)"] += ends
        o["gun4_ends"] += ends
        c["genomes with at least one GUN4-type gene end"] += ends > 0
        c["control gene ends (ends of other genes)"] += len(scan["controls"])
        c["motif copies (at most 2 mismatches)"] += len(scan["motifs"])
        o["motif_copies"] += len(scan["motifs"])
        c["genomes with at least one motif copy"] += len(scan["motifs"]) > 0
        for m in scan["motifs"]:
            c[f"motif copies with {m['mismatches']} mismatches"] += 1
            if near(m["y1"], m["pos"], 1500, R.Y1_GA):
                c["motif copies with a Y1 profile hit within 1,500 letters"] += 1
            if near(m["y1"], m["pos"], 300, R.Y1_GA):
                c["motif copies with a Y1 profile hit within 300 letters"] += 1
            for flank in (2000, 5000, 10000):
                if near(m["rt"], m["pos"], flank, RT_GA):
                    c[f"motif copies with a reverse transcriptase hit within {flank:,} letters"] += 1
            if near(m["rt"], m["pos"], 10000, 20.0):
                c["motif copies with a reverse transcriptase hit of 20 bits or more within 10,000 letters"] += 1
            if m["mismatches"] <= 1:
                c["motif copies with at most 1 mismatch"] += 1
                if near(m["y1"], m["pos"], 1500, R.Y1_GA):
                    c["motif copies with at most 1 mismatch and a Y1 profile hit within 1,500 letters"] += 1
                for flank in (2000, 5000, 10000):
                    if near(m["rt"], m["pos"], flank, RT_GA):
                        c[f"motif copies with at most 1 mismatch and a reverse transcriptase hit within {flank:,} letters"] += 1
    with open(out / "census.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("count\tvalue\n")
        for k in sorted(c):
            fh.write(f"{k}\t{c[k]}\n")
    cols = ["genomes", "gun4_ends", "motif_copies", "y1_intact", "y1_cut", "y1_remnant", "y1_none"]
    with open(out / "census_by_order.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("order\t" + "\t".join(cols) + "\n")
        for order in sorted(by_order):
            fh.write(order + "\t" + "\t".join(str(by_order[order][k]) for k in cols) + "\n")
    for k in sorted(c):
        print(f"{c[k]:>12}  {k}")


if __name__ == "__main__":
    main()
