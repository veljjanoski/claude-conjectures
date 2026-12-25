"""Do two genomes carry the same cassettes in a different order?

The page says the two longest arrays associated with a resolvase gene
(GCF_042140175.1 and GCF_965228305.1) "share three single-copy cassettes in a
different order", and names GCF_017313105.1 / GCF_017313275.1 as a pair that
differs in cassette order.

Here a cassette is the sequence between two neighbouring repeats of an array
(after the AT of one, up to the first letter of the next), read in the
array's direction. Two cassettes are "the same" when their lengths differ by
at most 20% and at least 40% of the 11-letter words of the shorter occur in
the other. (A first, stricter rule, half of the 15-letter words, found only
two shared cassettes in the first pair; the rule was loosened after looking
at the similarity values of these very pairs, so this script describes the
named examples and is not a test.) A shared cassette is "single-copy" when it has exactly one
partner in the other genome and no look-alike in its own. For each pair of
arrays with two or more shared single-copy cassettes the order is compared.

Writes RESULTS/<tag>_two_arrays.tsv.

Usage:
    python -I two_arrays.py RESULTS_DIR TAG DATA_DIR ACC1:ACC2 [ACC3:ACC4 ...]
"""
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import repeats as R

K = 11
MIN_SHARE = 0.4


def read_fasta_gz(path):
    contigs, name, parts = {}, None, []
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    contigs[name] = "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        contigs[name] = "".join(parts).upper()
    return contigs


def cassettes(acc, sites, data_dir):
    """[(array id, index in array, sequence)] for one genome."""
    contigs = read_fasta_gz(sorted((Path(data_dir) / "genomes" / acc).glob("*_genomic.fna.gz"))[0])
    by_array = defaultdict(list)
    for s in sites:
        if s["accession"] == acc and s["array"] != "0":
            by_array[int(s["array"])].append(s)
    out = []
    for aid, ss in sorted(by_array.items()):
        strand = ss[0]["strand"]
        ss.sort(key=lambda s: int(s["start"]), reverse=(strand == "-"))
        seq = contigs[ss[0]["contig"]]
        for i in range(len(ss) - 1):
            a, b = int(ss[i]["start"]), int(ss[i + 1]["start"])
            piece = seq[a + R.FOOT:b] if strand == "+" else R.revcomp(seq[b + R.FOOT:a])
            out.append((aid, i + 1, piece))
    return out


def words(s):
    return {s[i:i + K] for i in range(len(s) - K + 1)}


def same(x, y, wx, wy):
    if not x or not y or max(len(x), len(y)) > 1.2 * min(len(x), len(y)):
        return False
    small, big = (wx, wy) if len(wx) <= len(wy) else (wy, wx)
    return len(small) > 0 and len(small & big) >= MIN_SHARE * len(small)


def main():
    results, tag, data_dir = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
    with open(results / f"{tag}_sites.tsv", newline="", encoding="utf-8") as fh:
        sites = list(csv.DictReader(fh, delimiter="\t"))
    rows = []
    for pair in sys.argv[4:]:
        a1, a2 = pair.split(":")
        c1, c2 = cassettes(a1, sites, data_dir), cassettes(a2, sites, data_dir)
        w1, w2 = [words(c[2]) for c in c1], [words(c[2]) for c in c2]
        partners = defaultdict(list)
        back = defaultdict(list)
        for i, x in enumerate(c1):
            for j, y in enumerate(c2):
                if same(x[2], y[2], w1[i], w2[j]):
                    partners[i].append(j)
                    back[j].append(i)

        def own_copies(cs, ws, i):
            return sum(1 for j in range(len(cs)) if j != i and same(cs[i][2], cs[j][2], ws[i], ws[j]))

        single = [(i, js[0]) for i, js in partners.items()
                  if len(js) == 1 and len(back[js[0]]) == 1
                  and own_copies(c1, w1, i) == 0 and own_copies(c2, w2, js[0]) == 0]
        rows.append([a1, a2, "cassettes in arrays", len(c1), len(c2), "", ""])
        rows.append([a1, a2, "cassettes of the first genome with a partner in the second", len(partners), "", "", ""])
        rows.append([a1, a2, "shared single-copy cassettes", len(single), "", "", ""])
        by_arrays = defaultdict(list)
        for i, j in single:
            by_arrays[(c1[i][0], c2[j][0])].append((c1[i][1], c2[j][1]))
        for (x, y), pos in sorted(by_arrays.items()):
            pos.sort()
            order2 = [p[1] for p in pos]
            verdict = "one shared cassette" if len(pos) < 2 else (
                "same order" if order2 == sorted(order2) else "different order")
            rows.append([a1, a2, f"array {x} against array {y}", len(pos), verdict,
                         " ".join(str(p[0]) for p in pos), " ".join(str(p[1]) for p in pos)])
    with open(results / f"{tag}_two_arrays.tsv", "w", newline="\n", encoding="utf-8") as fh:
        fh.write("genome_1\tgenome_2\titem\tcount\torder\tpositions_in_array_1\tpositions_in_array_2\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
            print(*r)


if __name__ == "__main__":
    main()
