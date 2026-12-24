"""Known-answer control: plant repeats with and without a half-site in real
genomes and count them back.

Into each of the first N genomes of LIST.tsv (set "control-family" when the
listing has one, otherwise all), eight AAG or AAGC repeats are inserted at
random places and on random strands: four with a half-site (TTGC or TTGA, 0-3
letters before the repeat) and four without. The repeats are then counted with
the same functions as the real scan. The repeats that were already there must
be found unchanged, and the planted ones must be found with exactly the
planted lengths and half-sites.

Usage:
    python -I planted_control.py LIST.tsv DATA_DIR OUT.tsv N
"""
import csv
import os
import random
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ssr  # noqa: E402
from scan_genomes import read_fasta  # noqa: E402

TARGET = ("AAG", "AAGC")
UNITS = ("AAG", "AGA", "GAA", "AAGC", "AGCA", "GCAA", "CAAG")
FILL = "CTCCACAGTCACCTCA"            # neutral filler: no TTG, no repeat


def target_repeats(seq):
    """{(start, end): has a half-site at gap 0-3} for AAG/AAGC repeats of 20+."""
    out = {}
    for start, end, period, unit in ssr.find_repeats(seq, min_len=20):
        cls, orientation = ssr.canonical(unit)
        if cls in TARGET:
            flank5, run = ssr.oriented(seq, start, end, orientation)
            out[(start, end)] = ssr.has_site(ssr.half_sites(flank5, run), 0, 3)
    return out


def make_insert(rng, with_site):
    """(text, offset of the run in it, run length, has site), read 5'->3'."""
    while True:
        unit = rng.choice(UNITS)
        copies = rng.randint(-(-20 // len(unit)), 12)
        run = unit * copies
        if with_site:
            site = rng.choice(ssr.HALF_SITES)
            gap = rng.randint(0, 3)
            lead = site + "".join(rng.choice("CT") for _ in range(gap))
        else:
            lead = rng.choice(("CAGC", "GTCC", "CACG"))
        before = FILL[:8] + lead
        after = rng.choice("CT") + FILL[8:]
        text = before + run + after
        # the run must not grow into its neighbours, and nothing else may form
        if before[-1] == run[len(unit) - 1] or after[0] == run[0]:
            continue
        if with_site != ssr.has_site(ssr.half_sites(before, run), 0, 3):
            continue
        return text, len(before), len(run), with_site


def main():
    listing, data_dir, out_path, n = sys.argv[1], Path(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    with open(listing, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    pick = [r["accession"] for r in rows if r.get("set") == "control-family"] or \
           [r["accession"] for r in rows]
    pick = sorted(pick)[:n]
    total = dict(genomes=0, planted_with=0, found_with=0, planted_without=0, found_without=0,
                 length_ok=0, old_before=0, old_unchanged=0, unexpected=0)
    with open(out_path, "w", newline="\n") as fh:
        fh.write("accession\tplanted_with_site\tfound_with_site\tplanted_without_site\t"
                 "found_without_site\tplanted_found_at_planted_length\trepeats_already_there\t"
                 "of_them_unchanged\tunexpected_repeats\n")
        for acc in pick:
            rng = random.Random("cc228:planted:" + acc)
            files = sorted((data_dir / "genomes" / acc).glob("*_genomic.fna.gz"))
            contigs = [(nm, s) for nm, s in read_fasta(files[0])]
            name, seq = max(contigs, key=lambda c: len(c[1]))
            if len(seq) < 50000:
                continue
            old = target_repeats(seq)
            # insertion points, far from each other and from existing repeats
            points = []
            while len(points) < 8:
                p = rng.randrange(1000, len(seq) - 1000)
                if all(abs(p - q) > 2000 for q in points) and \
                        all(not (s - 500 <= p <= e + 500) for s, e in old) and \
                        "N" not in seq[p - 100:p + 100]:
                    points.append(p)
            points.sort()
            pieces, expect, shift, last = [], {}, 0, 0
            for i, p in enumerate(points):
                text, off, length, with_site = make_insert(rng, i % 2 == 0)
                if rng.random() < 0.5:
                    text, off = ssr.revcomp(text), len(text) - off - length
                pieces.append(seq[last:p])
                pieces.append(text)
                expect[(p + shift + off, p + shift + off + length)] = with_site
                shift += len(text)
                last = p
            pieces.append(seq[last:])
            new_seq = "".join(pieces)
            found = target_repeats(new_seq)
            moved, shift, j = {}, 0, 0              # old repeats, in new coordinates
            for (s, e), site in sorted(old.items()):
                while j < len(points) and points[j] <= s:
                    shift += len(pieces[2 * j + 1])
                    j += 1
                moved[(s + shift, e + shift)] = site
            c = dict(planted_with=sum(expect.values()),
                     planted_without=len(expect) - sum(expect.values()),
                     found_with=sum(1 for k, v in expect.items() if v and found.get(k) is True),
                     found_without=sum(1 for k, v in expect.items() if not v and found.get(k) is False),
                     length_ok=sum(1 for k in expect if k in found),
                     old_before=len(old),
                     old_unchanged=sum(1 for k, v in moved.items() if found.get(k) == v),
                     unexpected=sum(1 for k in found if k not in expect and k not in moved))
            total["genomes"] += 1
            for k, v in c.items():
                total[k] += v
            fh.write("\t".join([acc] + [str(c[k]) for k in ("planted_with", "found_with", "planted_without",
                                                              "found_without", "length_ok", "old_before",
                                                              "old_unchanged", "unexpected")]) + "\n")
        fh.write("\t".join(["all"] + [str(total[k]) for k in ("planted_with", "found_with", "planted_without",
                                                               "found_without", "length_ok", "old_before",
                                                               "old_unchanged", "unexpected")]) + "\n")
    print(", ".join(f"{k}={v}" for k, v in total.items()))


if __name__ == "__main__":
    main()
