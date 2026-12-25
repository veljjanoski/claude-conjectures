"""Tandem duplications at GUN4-type gene ends and the letter two places before their junction.

The page counts, in genome assemblies, a pyrimidine (C or T) "two nucleotides upstream" of the
junction of tandem duplications, on the strand that encodes Y1: 28 of 33 in or just upstream of
the variable segments against 9 of 24 farther away. The page does not give the alignments, the
segment coordinates or the list of duplications, so this is one reading:

  duplication  in a stored comparison of two haplotypes of one species, an event where one
               haplotype has extra letters that repeat the letters next to them exactly
               (... X X ... against ... X ...)
  exact        the repeat cannot be slid one letter left or right (no microhomology), so the
               junction between the two copies is at one place only
  junction     the place between the two copies. Positions are counted on the Y1 strand (the
               strand opposite to the GUN4 gene): -1, -2, ... are the letters before the
               junction read on that strand, +1, +2, ... the letters after it
  zone         "gene end": the junction lies between the end of the signature and the end of the
               stop codon; "upstream" / "downstream": elsewhere in the compared window

Each duplication is counted once per species (same repeat with the same 15 letters around it).

Writes OUT_DIR/duplications.tsv (one line each) and OUT_DIR/duplication_summary.tsv.

Usage:
    python -I duplications.py COMPARE_DIR OUT_DIR
"""
import collections
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rules as R  # noqa: E402

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
POSITIONS = [-4, -3, -2, -1, 1, 2, 3, 4]


def tandem(s, pos, length):
    """If the `length` letters at `pos` repeat the letters next to them, return (q, exact):
    s[q:q+length] == s[q+length:q+2*length] with q the leftmost such start; exact = the repeat
    cannot be slid by one letter either way. Else None."""
    if length < 1:
        return None
    x = s[pos:pos + length]
    if pos - length >= 0 and s[pos - length:pos] == x:
        q = pos - length
    elif s[pos + length:pos + 2 * length] == x:
        q = pos
    else:
        return None
    slid = False
    while q > 0 and s[q - 1] == s[q + length - 1]:
        q -= 1
        slid = True
    if q + 2 * length < len(s) and s[q + length] == s[q + 2 * length]:
        slid = True
    return q, not slid


def y1_letter(s, junction, k):
    """Letter at position k (see module text) of the Y1 strand around a junction of the GUN4 strand."""
    i = junction + (-k) - 1 if k < 0 else junction - k
    return COMP.get(s[i], "N") if 0 <= i < len(s) else "N"


def main():
    compare_dir, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    state = {}
    with open(compare_dir / "loci.jsonl", encoding="utf-8") as fh:
        for line in fh:
            l = json.loads(line)
            if l["hap"] is not None and R.is_gun4(l):
                key = (l["species"], l["hap"])
                cl = R.pair_class(R.y1_state(l), R.has_motif(l), state.get(key, "none"), False)
                state[key] = cl
    haps = {}
    base = collections.Counter()
    with open(compare_dir / "haps.jsonl", encoding="utf-8") as fh:
        for line in fh:
            h = json.loads(line)
            if (h["species"], h["hap"]) in state:
                haps[(h["species"], h["hap"])] = h
                base.update(h["seq"])
    seen, rows = set(), []
    with open(compare_dir / "pairs.jsonl", encoding="utf-8") as fh:
        for line in fh:
            p = json.loads(line)
            ka, kb = (p["species"], p["a"]), (p["species"], p["b"])
            if ka not in haps or kb not in haps:
                continue
            for e in p["rec"]["events"]:
                if e[1] and e[3]:
                    continue
                key, pos, length = (kb, e[2], e[3]) if e[1] == 0 else (ka, e[0], e[1])
                h = haps[key]
                s = h["seq"]
                t = tandem(s, pos, length)
                if t is None:
                    continue
                q, exact = t
                junction = q + length
                context = s[max(0, q - 15):q + 2 * length + 15]
                if (p["species"], context) in seen:
                    continue
                seen.add((p["species"], context))
                zone = "gene end" if h["sig"] <= junction <= h["after"] else \
                    ("upstream" if junction < h["sig"] else "downstream")
                rows.append([p["species"], state[key], zone, length, int(exact), junction - h["sig"],
                             h["after"] - junction, s[q:q + length][:40]] +
                            [y1_letter(s, junction, k) for k in POSITIONS])
    rows.sort()
    with open(out / "duplications.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("species\ty1_class\tzone\tlength\texact\tjunction_after_signature\tjunction_before_stop_end\t"
                 "unit\t" + "\t".join(f"y1_strand_{k:+d}" for k in POSITIONS) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    # background: share of C or T on the Y1 strand = share of A or G on the GUN4 strand of all windows
    acgt = sum(base[c] for c in "ACGT")
    background = (base["A"] + base["G"]) / acgt if acgt else float("nan")
    with open(out / "duplication_summary.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("subset\tzone\tduplications\t" + "\t".join(f"pyrimidine_at_{k:+d}" for k in POSITIONS)
                 + "\tbackground_pyrimidine_share\n")
        subsets = [("all lengths, exact", lambda r: r[4] == 1),
                   ("3 letters or more, exact", lambda r: r[4] == 1 and r[3] >= 3),
                   ("6 letters or more, exact", lambda r: r[4] == 1 and r[3] >= 6),
                   ("all lengths, any", lambda r: True),
                   ("exact, beside intact Y1", lambda r: r[4] == 1 and r[1] == "intact"),
                   ("exact, no Y1 and no motif", lambda r: r[4] == 1 and r[1] == "none")]
        for name, keep in subsets:
            for zone in ("gene end", "upstream", "downstream", "upstream or downstream"):
                sel = [r for r in rows if keep(r) and (r[2] == zone or (zone.startswith("upstream or") and r[2] != "gene end"))]
                counts = [sum(1 for r in sel if r[8 + i] in "CT") for i in range(len(POSITIONS))]
                fh.write(f"{name}\t{zone}\t{len(sel)}\t" + "\t".join(str(c) for c in counts) + f"\t{background:.3f}\n")
    print(f"{len(rows)} duplications, {sum(1 for r in rows if r[4])} exact; background {background:.3f}")


if __name__ == "__main__":
    main()
