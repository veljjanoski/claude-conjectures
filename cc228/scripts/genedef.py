"""Which predicted proteins count as "the gene" (the predicted nuclease).

The page: "A hidden Markov model identified proteins of 280-700 amino acids,
and those with the activator-interacting or polymerase core-binding domain of
sigma-54 were excluded." Its model is not published; this re-run's profiles
are built from the page's seed records (build_profiles.py).

Rules (all read the scores written by find_gene.py; a missing score is 0).
Every rule leaves out proteins with Sigma54_AID or Sigma54_CBD at Pfam's own
cutoff. The two family profiles are the "DBD part" (sigma-54-like) and the
"nuclease part".

main    both parts present (nuclease part at least 25 bits and DBD part at
        least 15 bits) in a protein of 280-700 amino acids. Either part alone
        is not enough: the nuclease-part profile also gives up to about 40
        bits to unrelated GIY-YIG nucleases.
strict  as main, with both parts at least 100 bits
loose   any sign of the gene, at any length: both parts weakly (15 and 10
        bits), or the nuclease part alone at 50 bits, or the DBD part alone at
        60 bits when it scores above Pfam's Sigma54_DBD (a real sigma-54
        scores higher on Pfam's model). Genomes with only a loose hit are kept
        out of both the gene set and the control set.
"""
AID_GA, CBD_GA = 23.8, 22.9          # Pfam gathering cutoffs
RULES = ("main", "strict", "loose")


def _f(row, key):
    v = row.get(key, "")
    return float(v) if v not in ("", None) else 0.0


def is_gene(row, rule="main"):
    if _f(row, "Sigma54_AID_score") >= AID_GA or _f(row, "Sigma54_CBD_score") >= CBD_GA:
        return False
    nuc, dbd, aa = _f(row, "cc228_nuc_score"), _f(row, "cc228_dbd_score"), int(row["aa"])
    if rule == "loose":
        return (nuc >= 15 and dbd >= 10) or nuc >= 50 or \
            (dbd >= 60 and dbd > _f(row, "Sigma54_DBD_score"))
    if not 280 <= aa <= 700:
        return False
    if rule == "strict":
        return nuc >= 100 and dbd >= 100
    if rule == "main":
        return nuc >= 25 and dbd >= 15
    raise ValueError(rule)


def best_rule(row):
    """The strictest rule the protein passes, or "" for none."""
    for rule in ("strict", "main", "loose"):
        if is_gene(row, rule):
            return rule
    return ""
