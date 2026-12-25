"""Compare the main scripts with the second program (second/second.py), call by call.

Reads COMPARE_DIR/loci.jsonl and pairs.jsonl (main scripts) and SECOND_DIR/loci.tsv,
pairs.tsv (second program), and writes OUT.tsv with the counts of agreement for
  loci        the set of GUN4-type gene ends, and for shared ones the Y1 state, motif, tail
  pairs       the set of comparable locus pairs, and for shared ones class and replacement
  species     per class, the number of species with a comparable pair and with a replacement
Every disagreement is printed.

Usage:
    python -I compare_second.py COMPARE_DIR SECOND_DIR OUT.tsv
"""
import collections
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pairs as P  # noqa: E402
import rules as R  # noqa: E402


def main():
    compare_dir, second_dir, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    mine_loci, by_hap = {}, collections.defaultdict(list)
    with open(compare_dir / "loci.jsonl", encoding="utf-8") as fh:
        for line in fh:
            l = json.loads(line)
            if not R.is_gun4(l):
                continue
            key = (l["accession"], l["contig"], l["sig_contig_pos"])
            l["_key"], l["_state"], l["_motif"], l["_tail"] = key, R.y1_state(l), R.has_motif(l), R.has_tail(l)
            mine_loci[key] = (l["_state"], int(l["_motif"]), int(l["_tail"]), l["strand"], l["stop"] - l["sig_end"])
            by_hap[(l["species"], l["hap"])].append(l)
    mine_pairs = {}

    def add(species, A, B, replacement, same):
        for i, x in enumerate(A):
            for y in (A[i + 1:] if same else B):
                if x["accession"] == y["accession"]:
                    continue
                k = (species,) + tuple(sorted([x["_key"], y["_key"]]))
                mine_pairs[k] = (R.pair_class(x["_state"], x["_motif"], y["_state"], y["_motif"]), int(replacement))

    for (species, hap), members in by_hap.items():
        first = members[0]
        if len(members) > 1 and first["hap_sig"] >= 600 and first["hap_len"] - first["hap_after"] >= 600:
            add(species, members, members, False, True)
    with open(compare_dir / "pairs.jsonl", encoding="utf-8") as fh:
        for line in fh:
            p = json.loads(line)
            A, B = by_hap.get((p["species"], p["a"])), by_hap.get((p["species"], p["b"]))
            if p.get("kind", "gun4") != "gun4" or not A or not B:
                continue
            c = P.classify(p["rec"], p["anchors"])
            if c["comparable"]:
                add(p["species"], A, B, c["replacement"], False)

    second_loci, second_pairs = {}, {}
    with open(second_dir / "loci.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            second_loci[(r["accession"], r["contig"], int(r["sig_pos"]))] = (
                r["y1_state"], int(r["motif"]), int(r["tail"]), r["strand"], int(r["sig_to_stop"]))
    with open(second_dir / "pairs.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = (r["species"],) + tuple(sorted([(r["accession_a"], r["contig_a"], int(r["sig_pos_a"])),
                                                (r["accession_b"], r["contig_b"], int(r["sig_pos_b"]))]))
            second_pairs[k] = (r["class"], int(r["replacement"]))

    rows = []
    for name, mine, second, fields in (("loci", mine_loci, second_loci, ["y1_state", "motif", "tail", "strand", "sig_to_stop"]),
                                       ("pairs", mine_pairs, second_pairs, ["class", "replacement"])):
        both = set(mine) & set(second)
        rows.append([name, "in both", len(both)])
        rows.append([name, "only in the main scripts", len(set(mine) - set(second))])
        rows.append([name, "only in the second program", len(set(second) - set(mine))])
        for k in sorted(set(mine) ^ set(second)):
            print("ONLY", "main" if k in mine else "second", name, k)
        for i, f in enumerate(fields):
            diff = [k for k in both if mine[k][i] != second[k][i]]
            rows.append([name, f"same {f}", len(both) - len(diff)])
            rows.append([name, f"different {f}", len(diff)])
            for k in sorted(diff):
                print("DIFF", name, f, k, mine[k][i], second[k][i])
        if name == "pairs":
            rows.append([name, "replacement in both", sum(1 for k in both if mine[k][1] and second[k][1])])
    # species counts per class: the main scripts' (from the pairs above) beside the second program's own table
    second_species = {}
    with open(second_dir / "species.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            second_species[r["class"]] = (int(r["species_with_comparable_pair"]), int(r["species_with_replacement"]))
    for cl in ("intact", "cut", "remnant", "motif", "none"):
        with_pair = {k[0] for k, v in mine_pairs.items() if v[0] == cl}
        with_repl = {k[0] for k, v in mine_pairs.items() if v[0] == cl and v[1]}
        rows.append(["species", f"{cl}: with a comparable pair, main scripts", len(with_pair)])
        rows.append(["species", f"{cl}: with a comparable pair, second program", second_species[cl][0]])
        rows.append(["species", f"{cl}: with a replacement, main scripts", len(with_repl)])
        rows.append(["species", f"{cl}: with a replacement, second program", second_species[cl][1]])
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("table\tcomparison\tcount\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
            print(*r, sep="\t")


if __name__ == "__main__":
    main()
