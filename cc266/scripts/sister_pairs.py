"""Pick sister-species pairs from the GTDB release 226 trees.

The page says: "19,991 NCBI assemblies, one per species in GTDB release 226 ...
about 16,300 were annotated. They formed 4,763 disjoint sister pairs". It does
not say how the 19,991 were picked or how a "sister pair" was defined. This
script makes those choices explicit:

  LEAVES   every species representative in bac120_r226.tree and ar53_r226.tree.
  KEEP     representatives that GTDB labels RS_ (the representative is a RefSeq
           assembly, GCF_...), so every genome is annotated by NCBI's own
           pipeline (in whatever version was current when it was annotated).
           Mixing in submitters' annotations would add gene-start noise.
  PRUNE    the tree is pruned to the kept leaves (choice PRUNE_FIRST below).
  PAIR     a pair is a "cherry": two kept leaves that are each other's only
           sibling after pruning. Cherries are disjoint by construction.
  GENUS    both members must carry the same GTDB genus (the page counts its
           pairs "in 2,063 genera").

Output columns: pair_id, domain, phylum, genus, acc_a, acc_b, species_a,
species_b, dist (sum of the two branch lengths below the cherry, substitutions
per site in the GTDB marker-protein tree), strict (1 if the two were already a
cherry in the unpruned tree, i.e. no unannotated species sits between them).

Usage:
    python -I sister_pairs.py GTDB_DIR OUT.tsv
"""
import gzip
import sys
from pathlib import Path

PRUNE_FIRST = True  # False: only cherries of the full, unpruned tree


def parse_newick(text):
    """Return (children, name, length) arrays for a Newick string.

    Iterative (GTDB trees are deep). Handles quoted labels, which in GTDB
    contain ':' and ';'. Node 0 is the root.
    """
    children, name, length = [[]], [""], [0.0]
    stack, cur, i, n = [], 0, 0, len(text)
    # 'cur' is the node whose label/length we are about to read
    while i < n:
        c = text[i]
        if c == "(":
            children.append([]); name.append(""); length.append(0.0)
            new = len(children) - 1
            children[cur].append(new)
            stack.append(cur)
            cur = new
            i += 1
        elif c == ",":
            parent = stack[-1]
            children.append([]); name.append(""); length.append(0.0)
            new = len(children) - 1
            children[parent].append(new)
            cur = new
            i += 1
        elif c == ")":
            cur = stack.pop()
            i += 1
        elif c == ";":
            break
        elif c == ":":
            j = i + 1
            while j < n and text[j] not in ",();":
                j += 1
            length[cur] = float(text[i + 1:j])
            i = j
        elif c == "'":
            j = text.index("'", i + 1)
            name[cur] = text[i + 1:j]
            i = j + 1
        elif c in " \n\r\t":
            i += 1
        else:
            j = i
            while j < n and text[j] not in ",():;":
                j += 1
            name[cur] = text[i:j]
            i = j
    if stack:
        raise ValueError("unbalanced parentheses")
    return children, name, length


def cherries(children, name, length, keep):
    """Cherries among the leaves for which keep(name) is true.

    Returns a list of (leaf_a, leaf_b, dist, strict). With PRUNE_FIRST the tree
    is pruned to kept leaves and unary nodes are collapsed (lengths added).
    """
    n = len(children)
    # post-order without recursion
    order, stack = [], [0]
    while stack:
        v = stack.pop()
        order.append(v)
        stack.extend(children[v])
    order.reverse()
    # rep[v]: None (no kept leaf below), or ('leaf', leaf_id, dist_to_v, pure)
    # or ('multi',). 'pure' is true while no pruning happened on the way up.
    rep = [None] * n
    out = []
    for v in order:
        kids = children[v]
        if not kids:
            if keep(name[v]):
                rep[v] = ("leaf", v, 0.0, True)
            continue
        alive = [(k, rep[k]) for k in kids if rep[k] is not None]
        dropped = len(alive) < len(kids)
        if not alive:
            continue
        if len(alive) == 1:
            k, r = alive[0]
            if r[0] == "leaf":
                rep[v] = ("leaf", r[1], r[2] + length[k], False)
            else:
                rep[v] = ("multi",)
            continue
        if len(alive) == 2 and all(r[0] == "leaf" for _, r in alive):
            (ka, ra), (kb, rb) = alive
            strict = (not dropped) and ra[3] and rb[3]
            if PRUNE_FIRST or strict:
                out.append((ra[1], rb[1], ra[2] + length[ka] + rb[2] + length[kb], strict))
        rep[v] = ("multi",)
    return out


def load_taxonomy(path):
    tax = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            acc, lineage = line.rstrip("\n").split("\t")
            tax[acc] = lineage
    return tax


def rank(lineage, prefix):
    for part in lineage.split(";"):
        if part.startswith(prefix):
            return part[3:]
    return ""


def main():
    gtdb, out_path = Path(sys.argv[1]), Path(sys.argv[2])
    rows = []
    for domain, stem in (("Bacteria", "bac120"), ("Archaea", "ar53")):
        tax = load_taxonomy(gtdb / f"{stem}_taxonomy_r226.tsv.gz")
        with gzip.open(gtdb / f"{stem}_r226.tree.gz", "rt") as fh:
            children, name, length = parse_newick(fh.read())
        leaves = [v for v in range(len(children)) if not children[v]]
        kept = sum(1 for v in leaves if name[v].startswith("RS_"))
        found = cherries(children, name, length, lambda s: s.startswith("RS_"))
        same = 0
        for a, b, dist, strict in found:
            la, lb = tax[name[a]], tax[name[b]]
            if rank(la, "g__") != rank(lb, "g__"):
                continue
            same += 1
            acc_a, acc_b = sorted((name[a][3:], name[b][3:]))
            sp = {name[a][3:]: rank(la, "s__"), name[b][3:]: rank(lb, "s__")}
            rows.append((domain, rank(la, "p__"), rank(la, "g__"), acc_a, acc_b,
                         sp[acc_a], sp[acc_b], dist, int(strict)))
        print(f"{domain}: {len(leaves)} species representatives, {kept} RefSeq; "
              f"{len(found)} cherries, {same} within one genus", file=sys.stderr)
    rows.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
    with open(out_path, "w", newline="\n") as fh:
        fh.write("pair_id\tdomain\tphylum\tgenus\tacc_a\tacc_b\tspecies_a\tspecies_b\tdist\tstrict\n")
        for i, r in enumerate(rows, 1):
            fh.write(f"P{i:05d}\t" + "\t".join(
                f"{x:.5f}" if isinstance(x, float) else str(x) for x in r) + "\n")
    print(f"wrote {len(rows)} pairs to {out_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
