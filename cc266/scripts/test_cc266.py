"""Unit tests on hand-made inputs. Run: python -I scripts/test_cc266.py"""
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sister_pairs  # noqa: E402
import spacers       # noqa: E402
import turnfit       # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"


def rand_protein(rng, n):
    return "".join(rng.choice(AA) for _ in range(n))


def mutate(rng, seq, every):
    """Change one residue in every `every`, never the first or last 10."""
    s = list(seq)
    for i in range(10 + every, len(s) - 10, every):
        s[i] = rng.choice([c for c in AA if c != s[i]])
    return "".join(s)


# ------------------------------------------------------------ sister pairs

def test_newick_and_cherries():
    text = "((RS_A:0.1,RS_B:0.2)'90:g__X; s__y':0.3,((RS_C:0.1,GB_D:0.1):0.2,RS_E:0.4):0.1,(GB_F:1,GB_G:1):1);"
    ch, name, length = sister_pairs.parse_newick(text)
    leaves = sorted(name[v] for v in range(len(ch)) if not ch[v])
    assert leaves == ["GB_D", "GB_F", "GB_G", "RS_A", "RS_B", "RS_C", "RS_E"], leaves
    assert "90:g__X; s__y" in name
    got = sister_pairs.cherries(ch, name, length, lambda s: s.startswith("RS_"))
    got = sorted((sorted((name[a], name[b])), round(d, 6), s) for a, b, d, s in got)
    # A-B is a cherry of the full tree (strict). C-E becomes one after GB_D is
    # pruned: distance 0.1 + 0.2 + 0.4, not strict. F-G are not kept.
    assert got == [(["RS_A", "RS_B"], 0.3, True), (["RS_C", "RS_E"], 0.7, False)], got
    old = sister_pairs.PRUNE_FIRST
    sister_pairs.PRUNE_FIRST = False
    try:
        got = sister_pairs.cherries(ch, name, length, lambda s: s.startswith("RS_"))
        assert [sorted((name[a], name[b])) for a, b, _, _ in got] == [["RS_A", "RS_B"]]
    finally:
        sister_pairs.PRUNE_FIRST = old


def test_three_way_split_is_not_a_cherry():
    ch, name, length = sister_pairs.parse_newick("(RS_A:1,RS_B:1,RS_C:1);")
    assert sister_pairs.cherries(ch, name, length, lambda s: True) == []


# ------------------------------------------------------------------- GFF

def gff_gene(seqid, start, end, strand, tag, prot=None, extra=""):
    """GFF rows for one gene; without a protein id it is a tRNA gene."""
    biotype = "protein_coding" if prot else "tRNA"
    rows = [f"{seqid}\tRefSeq\tgene\t{start}\t{end}\t.\t{strand}\t.\t"
            f"ID=gene-{tag};gene_biotype={biotype};locus_tag={tag}{extra}"]
    if prot:
        rows.append(f"{seqid}\tRefSeq\tCDS\t{start}\t{end}\t.\t{strand}\t0\t"
                    f"ID=cds-{prot};Parent=gene-{tag};protein_id={prot}")
    return rows


def test_parse_gff_and_neighbours():
    lines = ["##gff-version 3", "##sequence-region c1 1 50000"]
    lines += gff_gene("c1", 100, 400, "-", "g1", "P1")
    lines += gff_gene("c1", 501, 800, "+", "g2", "P2")            # divergent with g1, 100 bp
    lines += gff_gene("c1", 790, 1000, "+", "g3", "P3")           # overlaps g2 -> gap -11
    lines += gff_gene("c1", 1101, 1200, "-", "g4", "P4")          # convergent with g3
    lines += gff_gene("c1", 1300, 1372, "-", "t1")                # RNA gene, not intact
    lines += gff_gene("c1", 1500, 1800, "-", "g5", "P5", extra=";pseudo=true")
    lines += gff_gene("c1", 2000, 3000, "+", "g6", "P6")
    lines += gff_gene("c1", 2100, 2200, "+", "g7", "P7")          # nested in g6
    lines += gff_gene("c1", 3101, 3200, "+", "g8", "P8")
    lines += ["c1\tRefSeq\tdirect_repeat\t3010\t3090\t.\t+\t.\tID=id-1;rpt_family=CRISPR"]
    contig_len, genes, repeats = spacers.parse_gff(lines)
    assert contig_len == {"c1": 50000}
    g = {x["tag"]: x for x in genes["c1"]}
    assert [x["tag"] for x in genes["c1"]] == ["g1", "g2", "g3", "g4", "t1", "g5", "g6", "g7", "g8"]
    assert g["g1"]["intact"] and g["g1"]["protein"] == "P1"
    assert not g["t1"]["intact"] and not g["g5"]["intact"]
    assert repeats == {"c1": [(3010, 3090)]}
    nb = [(a["tag"], b["tag"], gap) for a, b, gap in spacers.neighbours(genes["c1"])]
    # g7 is nested in g6, so neither g6-g7 nor g7-g8 is a neighbour pair
    assert nb == [("g1", "g2", 100), ("g2", "g3", -11), ("g3", "g4", 100), ("g4", "t1", 99),
                  ("t1", "g5", 127), ("g5", "g6", 199)], nb
    assert spacers.spacer_type("-", "+") == "divergent"
    assert spacers.spacer_type("+", "-") == "convergent"
    assert spacers.spacer_type("+", "+") == spacers.spacer_type("-", "-") == "tandem"


# ------------------------------------------------------------- orthologs

def test_orthologs_and_ties():
    rng = random.Random(1)
    a = [rand_protein(rng, 200) for _ in range(6)]
    b = [mutate(rng, s, 12) for s in a]           # ~92% identical copies
    b = [b[3], b[0], b[5], b[1], rand_protein(rng, 200)]  # shuffled, two dropped, one new
    got = spacers.orthologs(a, b)
    assert {ia: ib for ia, (ib, _) in got.items()} == {3: 0, 0: 1, 5: 2, 1: 3}, got
    assert all(0.3 < c <= 1 for _, c in got.values())
    # two identical copies in one genome tie, so neither is called an ortholog
    got = spacers.orthologs([a[0], a[0], a[1]], [b[1], b[3]])
    assert {ia: ib for ia, (ib, _) in got.items()} == {2: 1}, got
    # unrelated proteins share no 5-mers
    assert spacers.orthologs([a[0]], [rand_protein(rng, 200)]) == {}


def test_ends_agree():
    p = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV"
    assert spacers.ends_agree(p, p, True) and spacers.ends_agree(p, p, False)
    longer = "MSSPLRT" + p                        # 7 extra residues at the start
    assert not spacers.ends_agree(p, longer, True)   # start moved
    assert spacers.ends_agree(p, longer, False)      # end unchanged


# -------------------------------------------------------------- matching

def make_genome(layout, proteins, contig="c", length=100000):
    """layout: list of (start, end, strand, name); proteins: {name: sequence}."""
    contig_len = {contig: length}
    glist = []
    for pos, (start, end, strand, name) in enumerate(sorted(layout)):
        glist.append({"id": "gene-" + name, "seqid": contig, "start": start, "end": end,
                      "strand": strand, "protein": name, "tag": name, "pos": pos,
                      "intact": name in proteins, "seq": proteins.get(name)})
    return contig_len, {contig: glist}, {}


def mirror(layout, length):
    """Reverse-complement a layout on a contig of the given length."""
    flip = {"+": "-", "-": "+"}
    return [(length - e + 1, length - s + 1, flip[st], n) for s, e, st, n in layout]


def test_match_spacers():
    rng = random.Random(2)
    names = ["u2", "u1", "L", "R", "d1", "d2", "x", "y"]
    prot_a = {n: rand_protein(rng, 150) for n in names}
    prot_b = {n: mutate(rng, s, 15) for n, s in prot_a.items()}
    # genome A:  u2> u1>  <L  R>  d1> d2>  x> <y
    lay_a = [(1001, 1450, "+", "u2"), (1501, 1950, "+", "u1"), (2001, 2450, "-", "L"),
             (2551, 3000, "+", "R"), (3101, 3550, "+", "d1"), (3601, 4050, "+", "d2"),
             (5001, 5450, "+", "x"), (5501, 5950, "-", "y")]
    # genome B: the L-R spacer is 11 bp longer (everything from R on shifts by 11)
    lay_b = [(s + (11 if s >= 2551 else 0), e + (11 if s >= 2551 else 0), st, n)
             for s, e, st, n in lay_a]
    for b_layout in (lay_b, mirror(lay_b, 100000)):
        rows, n_orth = spacers.match_spacers(make_genome(lay_a, prot_a), make_genome(b_layout, prot_b))
        assert n_orth == 8
        by = {(r["a_left"], r["a_right"]): r for r in rows}
        r = by[("L", "R")]
        assert (r["type"], r["len_a"], r["len_b"]) == ("divergent", 100, 111), r
        assert r["ctx"] == 2 and r["bound_ok"] == 1 and r["contig_min"] == 100000
        assert by[("x", "y")]["type"] == "convergent" and by[("x", "y")]["len_a"] == 50
        assert by[("x", "y")]["ctx"] == 0
        assert by[("u1", "L")]["type"] == "convergent" and by[("R", "d1")]["type"] == "tandem"
        assert by[("u1", "L")]["len_a"] == by[("u1", "L")]["len_b"] == 50
        assert len(rows) == 7      # every neighbour pair of A is matched
    # if R is inverted in genome B the pair is no longer the same arrangement
    lay_inv = [(s, e, ("-" if n == "R" else st), n) for s, e, st, n in lay_b]
    rows, _ = spacers.match_spacers(make_genome(lay_a, prot_a), make_genome(lay_inv, prot_b))
    assert ("L", "R") not in {(r["a_left"], r["a_right"]) for r in rows}
    # a gene inserted between L and R in genome B breaks the match
    lay_ins = lay_b + [(2470, 2540, "+", "new")]
    rows, _ = spacers.match_spacers(make_genome(lay_a, prot_a), make_genome(lay_ins, prot_b))
    assert ("L", "R") not in {(r["a_left"], r["a_right"]) for r in rows}
    # a start-codon shift in R (7 residues longer in B) clears bound_ok
    prot_shift = dict(prot_b, R="MSSPLRT" + prot_b["R"])
    rows, _ = spacers.match_spacers(make_genome(lay_a, prot_a), make_genome(lay_b, prot_shift))
    by = {(r["a_left"], r["a_right"]): r for r in rows}
    assert by[("L", "R")]["bound_ok"] == 0
    assert by[("R", "d1")]["bound_ok"] == 1    # R's END bounds that spacer, and is unchanged


# ------------------------------------------------------------------ fits

def planted(amp, period, n0=5000.0, slope=-1.2, lo=1, hi=100):
    d = np.arange(lo, hi + 1, dtype=float)
    mu = n0 * d ** slope * np.exp(amp * np.cos(2 * np.pi * d / period))
    out = np.zeros(hi + 1)
    out[lo:] = mu
    return out


def test_preference_recovers_planted_wave():
    c = planted(0.14, 11.2)
    a, _ = turnfit.preference(c)
    assert abs(a - 0.14) < 1e-6, a
    assert abs(turnfit.preference(planted(0.0, 11.2))[0]) < 1e-8
    a, _ = turnfit.preference(c, free_phase=True)
    assert abs(a - 0.14) < 1e-6
    amp, peak = turnfit.wave(c)
    assert abs(amp - 0.14) < 1e-6 and min(peak, 11.2 - peak) < 1e-4
    # a wave that peaks at HALF turns: negative preference, peak near 5.6 bp
    half = planted(-0.14, 11.2)
    assert abs(turnfit.preference(half, free_phase=True)[0] + 0.14) < 1e-6
    amp, peak = turnfit.wave(half)
    assert abs(amp - 0.14) < 1e-6 and abs(peak - 5.6) < 1e-4
    assert turnfit.best_period(turnfit.preference, half) == (None, None) or \
        turnfit.best_period(turnfit.preference, half)[0] != 11.2
    assert turnfit.best_period(turnfit.preference, planted(0.14, 10.5))[0] == 10.5
    assert turnfit.best_period(turnfit.preference, c)[0] == 11.2
    # relative frequency at a whole turn and at 1.5 turns
    assert abs(turnfit.relative_frequency(c, (11,)) - np.exp(0.14 * np.cos(2 * np.pi * 11 / 11.2))) < 1e-6
    assert turnfit.relative_frequency(c, (17,)) < 0.88


def test_excess_recovers_planted_difference():
    div, conv = planted(0.25, 11.2, 4000, -1.0), planted(0.05, 11.2, 9000, -1.4)
    e, _ = turnfit.excess(div, conv)
    assert abs(e - 0.20) < 1e-6, e
    assert abs(turnfit.excess(conv, conv)[0]) < 1e-8
    assert turnfit.best_period(turnfit.excess, div, conv)[0] == 11.2
    e, _ = turnfit.excess(div, conv, lo=15)
    assert abs(e - 0.20) < 1e-6


def test_multiple_of_three_term():
    c = planted(0.0, 11.2)
    c[3::3] *= 1.5                                  # codon-sized steps only, no wave
    plain = turnfit.preference(c)[0]
    fixed = turnfit.preference(c, mult3=True)[0]
    assert abs(fixed) < 1e-8 and abs(plain) > abs(fixed)
    # a codon effect that fades with size is not removed by the indicator,
    # but leaving multiples of 3 out of the fit removes it exactly
    div, conv = planted(0.0, 11.2), planted(0.0, 11.2, 9000, -1.4)
    d = np.arange(3, 101, 3)
    div[3::3] *= 1 + np.exp(-d / 20.0)
    assert abs(turnfit.excess(div, conv)[0]) > 1e-3
    assert abs(turnfit.excess(div, conv, drop3=True)[0]) < 1e-8
    assert abs(turnfit.preference(div, drop3=True)[0]) < 1e-8
    wave3 = planted(0.2, 11.2)
    assert abs(turnfit.preference(wave3, drop3=True)[0] - 0.2) < 1e-6


def test_collect_readings():
    import collect
    base = {"type": "divergent", "len_a": 100, "len_b": 111, "contig_min": 50000, "cont": 0.2,
            "bound_ok": True, "ctx": 2, "rep": False, "ident": 0}
    R = collect.READINGS
    assert all(R[n](base) for n in R if not n.startswith(("len_", "cont_50", "bound_not_ok")))
    assert R["len_100_199"](base) and not R["len_30_99"](base) and not R["len_200_700"](base)
    assert not R["cont_50"](base) and R["cont_50"](dict(base, cont=0.5))
    short = dict(base, len_a=29)
    assert not R["page_filters"](short) and R["no_length"](short)
    assert not R["page_filters"](dict(base, len_b=701))
    assert not R["page_filters"](dict(base, contig_min=19999)) and R["no_length"](dict(base, contig_min=1))
    rep = dict(base, rep=True)
    assert not R["page_filters"](rep) and R["with_repeats"](rep)
    assert not R["page_filters"](dict(base, cont=0.1999)) and R["cont_any"](dict(base, cont=0.0))
    assert not R["bound_ok"](dict(base, bound_ok=False)) and not R["six_genes"](dict(base, ctx=1))
    assert not R["bound_not_ok"](base) and R["bound_not_ok"](dict(base, bound_ok=False))
    assert not R["bound_not_ok"](dict(base, bound_ok=False, len_a=29))
    row = collect.parse_row({"type": "tandem", "len_a": "40", "len_b": "33", "contig_min": "20000",
                             "cont": "0.2000", "bound_ok": "1", "ctx": "0", "rep": "0", "ident": "2"})
    assert R["page_filters"](row) and row["ident"] == 2 and not R["six_genes"](row)


def test_bootstrap_and_genus_cap():
    import turn_stats
    units = np.zeros((3, 3, 101), dtype=np.int64)
    units[0, 0, 10], units[1, 0, 10], units[2, 2, 10] = 5000, 10, 40
    keys, summed = turn_stats.by_group(units, ["g1", "g2", "g1"])
    assert keys == ["g1", "g2"] and summed[0, 0, 10] == 5000 and summed[0, 2, 10] == 40
    pooled = turn_stats.capped(summed)                 # g1 has 5040 > 1000 -> scaled
    assert abs(pooled[0, 10] - (5000 * 1000 / 5040 + 10)) < 1e-9
    twice = turn_stats.capped(summed, np.array([2.0, 0.0]))
    assert abs(twice[0, 10] - 2 * 5000 * 1000 / 5040) < 1e-9
    rng = np.random.default_rng(0)
    ci = turn_stats.bootstrap(units, lambda p: {"n": p[0, 10], "none": None}, 400, rng)
    assert ci["n"][0] == 30 or ci["n"][0] == 0 or ci["n"][0] == 20   # all-small draws exist
    assert ci["n"][1] == 15000 or ci["n"][1] >= 10000
    assert np.isnan(ci["none"][0]) and ci["none"][2] == 1.0


def test_step3_ratio():
    import turn_stats
    flat = np.full(101, 50.0)
    assert turn_stats.step3(flat) == 1.0
    saw = flat.copy()
    saw[np.arange(101) % 3 == 0] = 100.0
    assert turn_stats.step3(saw) == 2.0
    assert turn_stats.step3(np.zeros(101)) is None


def test_poisson_noise_is_unbiased_enough():
    rng = np.random.default_rng(3)
    mu = planted(0.14, 11.2, 60000.0)
    est = [turnfit.preference(rng.poisson(mu))[0] for _ in range(200)]
    assert abs(np.mean(est) - 0.14) < 0.005, np.mean(est)


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print("ok  ", t.__name__)
    print(f"{len(tests)} tests passed")
