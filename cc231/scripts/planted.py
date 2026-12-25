"""Known-answer control for the replacement rule.

Takes real GUN4-type gene-end windows (haps.jsonl from compare_loci.py), makes an edited copy
of each, and asks the rule whether the pair (original, copy) is comparable and a replacement.

  made-up replacements   a stretch of the gene end swapped for random letters (should be called)
  look-alikes            edits that are not replacements (should not be called): scattered
                         single-letter changes, a diverged stretch, an insertion, a deletion,
                         a tandem duplication, a homopolymer length change, a run of N (assembly
                         gap), a flank cut by a contig end, a replacement with three changes in a
                         flank; and an inversion, which the rule cannot tell from a replacement

Writes OUT.tsv: edit, windows, comparable, replacement, share called.

Usage:
    python -I planted.py COMPARE_DIR OUT.tsv [n=400] [draw=1]
"""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gun4lib as g  # noqa: E402
import pairs as P  # noqa: E402

OTHER = {"A": "C", "C": "G", "G": "T", "T": "A"}


def rnd(r, n):
    return "".join(r.choice("ACGT") for _ in range(n))


def change(seq, positions):
    s = list(seq)
    for p in positions:
        s[p] = OTHER.get(s[p], "A")
    return "".join(s)


def edits(r, seq, S, A):
    """Yield (name, edited sequence, S', A'). Edits sit between the signature end and the stop codon."""
    room = A - 3 - S

    def place(length):                       # start of a stretch of `length` letters inside the gene end
        return r.randrange(S + 10, A - 3 - length - 10)

    for L in (12, 15, 20, 30, 50, 100):
        if room < L + 30:
            continue
        p = place(L)
        yield f"replace {L} letters by {L} random", seq[:p] + rnd(r, L) + seq[p + L:], S, A
        new = rnd(r, r.randint(L, 2 * L))
        yield f"replace {L} letters by {L} to {2 * L} random", seq[:p] + new + seq[p + L:], S, A + len(new) - L
    if room >= 80:
        p = place(50)
        swapped = seq[:p] + rnd(r, 50) + seq[p + 50:]
        # flank changes are planted within 590 letters of the swapped stretch, at least 13 apart
        left = sorted(r.sample(range(p - 590, p - 20, 15), 3))
        right = sorted(r.sample(range(p + 70, p + 640, 15), 2))
        yield "replace 50 + 2 changes in each flank", change(swapped, left[:2] + right), S, A
        yield "replace 50 + 3 changes in the left flank", change(swapped, left), S, A
        yield "replace 50, sequence cut 300 letters after the stretch", swapped[:p + 350], S, A
        yield "run of 50 N", seq[:p] + "N" * 50 + seq[p + 50:], S, A
        yield "inversion of 50 letters", seq[:p] + g.revcomp(seq[p:p + 50]) + seq[p + 50:], S, A
        for pct in (20, 30, 40):
            pos = r.sample(range(p, p + 50), 50 * pct // 100)
            yield f"50 letters with {pct}% changed", change(seq, pos), S, A
    for pct in (1, 5):
        pos = r.sample(range(S, A - 3), max(1, room * pct // 100))
        yield f"{pct}% single-letter changes over the gene end", change(seq, pos), S, A
    for L in (12, 30, 100):
        if room < L + 30:
            continue
        p = place(L)
        yield f"insertion of {L} random letters", seq[:p] + rnd(r, L) + seq[p:], S, A + L
        yield f"deletion of {L} letters", seq[:p] + seq[p + L:], S, A - L
        yield f"tandem duplication of {L} letters", seq[:p + L] + seq[p:p + L] + seq[p + L:], S, A + L
    runs = [i for i in range(S + 5, A - 10) if seq[i] == seq[i + 1] == seq[i + 2] and seq[i - 1] != seq[i]]
    if runs:
        p = r.choice(runs)
        yield "homopolymer one letter longer", seq[:p] + seq[p] + seq[p:], S, A + 1


def main():
    compare_dir, out = Path(sys.argv[1]), sys.argv[2]
    n, draw = 400, 1
    for a in sys.argv[3:]:
        k, v = a.split("=")
        n, draw = (int(v), draw) if k == "n" else (n, int(v))
    haps = []
    with open(compare_dir / "haps.jsonl", encoding="utf-8") as fh:
        for line in fh:
            h = json.loads(line)
            if h["kind"] == "gun4" and h["sig"] >= 790 and len(h["seq"]) - h["after"] >= 790 \
                    and set(h["seq"]) <= set("ACGT") and h["after"] - h["sig"] >= 60:
                haps.append(h)
    haps.sort(key=lambda h: (h["species"], h["hap"]))
    r = random.Random(231_000 + draw)
    picked = r.sample(haps, min(n, len(haps)))
    tally, order = {}, []
    for h in picked:
        for name, seq2, S2, A2 in edits(r, h["seq"], h["sig"], h["after"]):
            c = P.classify(P.compare(h["seq"], seq2), (h["sig"], h["after"], S2, A2))
            if name not in tally:
                tally[name] = [0, 0, 0]
                order.append(name)
            tally[name][0] += 1
            tally[name][1] += c["comparable"]
            tally[name][2] += c["replacement"]
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("edit\twindows\tcomparable\treplacement\tshare_called\n")
        for name in order:
            t = tally[name]
            fh.write(f"{name}\t{t[0]}\t{t[1]}\t{t[2]}\t{t[2] / t[0]:.3f}\n")
    print(f"{len(picked)} windows from {len({h['species'] for h in picked})} species, draw {draw}")


if __name__ == "__main__":
    main()
