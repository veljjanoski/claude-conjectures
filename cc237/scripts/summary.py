"""Collect the numbers quoted in the README from the result tables.

Reads RESULTS_DIR (output of scan_stats.py, null_sim.py, coherence.py,
fit_species.py, pool_slopes.py, decay_sim.py, align_outgroups.py,
fit_outgroup.py, pool_outgroup.py and outgroup_sim.py) and writes
RESULTS_DIR/summary.txt. Computes nothing new except medians and counts.

Usage:
    python -I summary.py RESULTS_DIR
"""
import csv
import math
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import popfit as F  # noqa: E402


def table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def part3(res, say):
    """Section 3: the outgroup tests."""
    say("")
    say("PART 3: outgroup tests (new letters that improve the fit against new letters that worsen it)")
    choice = table(res / "outgroup_choice.tsv")
    info = {(r["species"], r["variant"]): r for r in table(res / "outgroup_info.tsv")}
    tests = {(r["species"], r["variant"], r["component"], r["test"]): r for r in table(res / "outgroup_tests.tsv")}
    pooled = {(r["source"], r["variant"], r["component"], r["test"]): r for r in table(res / "outgroup_pooled.tsv")}
    species = sorted({k[0] for k in info})
    say("outgroups used (share of the reference lined up, share of lined-up letters that differ):")
    for sp in species:
        used = [r for r in choice if r["species"] == sp and r["use"] == "outgroup"]
        nxt = [r for r in choice if r["species"] == sp and r["use"] == "next"]
        say(f"  {sp}: " + "; ".join(f"{r['candidate']} ({r['candidate_species']}, {float(r['lined_up_share']):.2f}, "
                                    f"{float(r['mismatch']):.3f})" for r in used)
            + (f"; also lined up: {', '.join(r['candidate'] for r in nxt)}" if nxt else ""))
    shares = [float(r["lined_up_share"]) for r in choice if r["use"] == "outgroup"]
    say(f"  lined-up share of the outgroups used: {min(shares):.2f} to {max(shares):.2f}")
    say("per species, main variant: genomes | fourfold SNPs | polarised | fixed differences | "
        "share of SNPs at which the two outgroups disagree | measured error share | share of fixed "
        "differences directed correctly under a constant rate")
    for sp in species:
        i = info[(sp, "main")]
        say(f"  {sp}: {i['genomes']} | {i['snps_in_class']} | {i['snps_polarised']} | {i['fixed_differences']} | "
            f"{float(i['snps_outgroups_disagree']):.2f} | "
            f"{float(tests[(sp, 'main', 'whole', 'error_share')]['value']):.3f} | {float(i['directed_share']):.2f}")
    tot = lambda col: sum(int(info[(sp, "main")][col]) for sp in species)   # noqa: E731
    say(f"  totals: {tot('snps_in_class')} fourfold SNPs, {tot('snps_polarised')} polarised, "
        f"{tot('fixed_differences')} fixed differences")

    def cell(source, variant, comp, test, ratio=False):
        r = pooled[(source, variant, comp, test)]
        a, b, c = (r["ratio"], r["ratio_lo"], r["ratio_hi"]) if ratio else (r["pooled"], r["lo"], r["hi"])
        dec = 2 if ratio or test.startswith("slope") else 3
        return (f"{float(a):.{dec}f} ({float(b):.{dec}f} to {float(c):.{dec}f}); above zero in {r['positive']}, "
                f"clearly in {r['clearly_positive']}, clearly below in {r['clearly_negative']} of {r['species']}")
    for comp in ("whole", "control_whole"):
        say(f"pooled over the species, main variant, {comp}:")
        say(f"  frequency difference: {cell('real', 'main', comp, 'freq_diff')}")
        say(f"  frequency difference, all SNPs: {cell('real', 'main', comp, 'freq_diff_all')}")
        say(f"  selection slope: {cell('real', 'main', comp, 'slope')}")
        for t in ("slope_no_error", "slope_error_doubled", "slope_error_disagreement", "slope_error_10pct",
                  "slope_error_25pct"):
            if ("real", "main", comp, t) in pooled:
                say(f"    {t}: {cell('real', 'main', comp, t)}")
        say(f"  McDonald-Kreitman ratio: {cell('real', 'main', comp, 'ln_mk', ratio=True)}")
    say("per species, main variant, whole | control: frequency difference; slope; McDonald-Kreitman ratio")
    for sp in species:
        parts = []
        for comp in ("whole", "control_whole"):
            f, sl, mk = (tests[(sp, "main", comp, t)] for t in ("freq_diff", "slope", "ln_mk"))
            parts.append(f"{float(f['value']):.3f} ({float(f['lo']):.3f} to {float(f['hi']):.3f}); "
                         f"{float(sl['value']):.2f} ({float(sl['lo']):.2f} to {float(sl['hi']):.2f}); "
                         f"{math.exp(float(mk['value'])):.2f} ({math.exp(float(mk['lo'])):.2f} to "
                         f"{math.exp(float(mk['hi'])):.2f})")
        say(f"  {sp}: " + " | ".join(parts))
    fd = [float(tests[(sp, "main", "whole", "freq_diff")]["value"]) for sp in species]
    mk = [math.exp(float(tests[(sp, "main", "whole", "ln_mk")]["value"])) for sp in species]
    ctl = [float(tests[(sp, "main", "control_whole", "slope")]["value"]) for sp in species]
    say(f"  ranges: frequency difference {min(fd):.3f} to {max(fd):.3f}; McDonald-Kreitman ratio "
        f"{min(mk):.2f} to {max(mk):.2f}; control slope {min(ctl):.2f} to {max(ctl):.2f}")
    say("variants (pooled, whole | control): frequency difference; slope; McDonald-Kreitman ratio [species]")
    for v in sorted({k[1] for k in pooled if k[0] == "real"}):
        parts = []
        for comp in ("whole", "control_whole"):
            parts.append("; ".join([f"{float(pooled[('real', v, comp, 'freq_diff')]['pooled']):.3f}",
                                    f"{float(pooled[('real', v, comp, 'slope')]['pooled']):.2f}",
                                    f"{float(pooled[('real', v, comp, 'ln_mk')]['ratio']):.2f}"]))
        say(f"  {v}: " + " | ".join(parts) + f" [{pooled[('real', v, 'whole', 'slope')]['species']}]")
    say("the page's thresholds:")
    for r in table(res / "outgroup_criteria.tsv"):
        say(f"  {r['component']}: {r['criterion']}: {r['result']}")
    if (res / "outgroup_sim.tsv").exists():
        say("known-answer control (made-up changes in the real genomes), pooled, whole | control:")
        for sc in ("decay", "decay_outgroups_changed", "decay_outgroups_noisy", "decay_snps_shared", "selection"):
            for t, label in (("freq_diff", "frequency difference"), ("slope", "slope"),
                             ("slope_no_error", "slope with no allowance for wrong calls"),
                             ("slope_error_disagreement", "slope with the allowance from outgroup disagreement"),
                             ("slope_error_25pct", "slope with an allowance of at least 25%"),
                             ("ln_mk", "McDonald-Kreitman ratio")):
                say(f"  {sc}, {label}: " + " | ".join(cell(sc, "main", comp, t, ratio=t == "ln_mk")
                                                     for comp in ("whole", "control_whole")))
        say("one outgroup instead of two (whole pattern): frequency difference; slope with no allowance")
        for src in ("real", "decay_outgroups_noisy", "decay_snps_shared"):
            if (src, "first_outgroup_only", "whole", "freq_diff") not in pooled:
                continue
            parts = []
            for v in ("main", "first_outgroup_only"):
                f, sl = pooled[(src, v, "whole", "freq_diff")], pooled[(src, v, "whole", "slope_no_error")]
                parts.append(f"{v}: {float(f['pooled']):.3f} ({float(f['lo']):.3f} to {float(f['hi']):.3f}); "
                             f"{float(sl['pooled']):.2f} ({float(sl['lo']):.2f} to {float(sl['hi']):.2f})")
            say(f"  {src}: " + " | ".join(parts))
        sim_info = [r for r in table(res / "outgroup_sim_info.tsv") if r["variant"] == "main"]
        for sc in ("decay", "decay_outgroups_changed", "decay_outgroups_noisy", "decay_snps_shared", "selection"):
            rows = [r for r in sim_info if r["scenario"] == sc]
            dis = [float(r["snps_outgroups_disagree"]) for r in rows]
            say(f"  {sc}: polarised SNPs {sum(int(r['snps_polarised']) for r in rows)}, fixed differences "
                f"{sum(int(r['fixed_differences']) for r in rows)}, outgroups disagree at "
                f"{min(dis):.2f} to {max(dis):.2f} of SNPs")
        sec2 = table(res / "outgroup_sim_section2.tsv")
        say("section 2's slope when selection is known to act (scenario selection; as worded / frequency-weighted):")
        for cls, model in (("silent", "adjusted"), ("silent", "plain"), ("fourfold", "plain")):
            for comp in ("whole", "control_whole"):
                vals = []
                for scale in ("major_allele", "frequency_weighted"):
                    d = [r for r in sec2 if (r["site_class"], r["model"], r["scale"], r["component"])
                         == (cls, model, scale, comp) and float(r["se"]) > 0]
                    p, se, _ = F.random_effects([float(r["slope"]) for r in d], [float(r["se"]) for r in d])
                    vals.append(f"{p:.2f} ({p - 1.96 * se:.2f} to {p + 1.96 * se:.2f})")
                say(f"  {cls}, {model}, {comp}: " + " / ".join(vals) + f" [{len(d)} species]")
        # the same eight species in the real data, for comparison
        real = table(res / "species_slopes.tsv")
        for scale in ("major_allele", "frequency_weighted"):
            d = [r for r in real if r["species"] in species and (r["variant"], r["site_class"], r["snp_subset"],
                 r["model"], r["scale"], r["component"]) == ("main", "silent", "all", "adjusted", scale, "whole")]
            p, se, _ = F.random_effects([float(r["slope"]) for r in d], [float(r["se"]) for r in d])
            say(f"  real genomes, the same {len(d)} species, silent, adjusted, whole, {scale}: "
                f"{p:.2f} ({p - 1.96 * se:.2f} to {p + 1.96 * se:.2f})")
        dec = table(res / "decay_sim_slopes.tsv")
        for scale in ("major_allele", "frequency_weighted"):
            d = [r for r in dec if r["species"] in species and (r["scenario"], r["variant"], r["site_class"],
                 r["snp_subset"], r["model"], r["scale"], r["component"])
                 == ("old_letter_follows", "main", "silent", "all", "adjusted", scale, "whole")]
            p, se, _ = F.random_effects([float(r["slope"]) for r in d], [float(r["se"]) for r in d])
            say(f"  decay control of section 2, the same {len(d)} species, {scale}: "
                f"{p:.2f} ({p - 1.96 * se:.2f} to {p + 1.96 * se:.2f})")


def main():
    res = Path(sys.argv[1])
    out = []
    say = out.append

    # ---------------------------------------------------------------- part 1
    stats = table(res / "genome_stats.tsv")
    summ = {(r["variant"], r["reading"], r["group"]): r for r in table(res / "scan_summary.tsv")}
    scan = [r for r in stats if r["group"] in ("Bacteroidales", "RFP12")]
    say("PART 1: the scan")
    say(f"genomes measured: scan set {len(scan)} "
        f"(Bacteroidales {sum(r['group'] == 'Bacteroidales' for r in scan)}, "
        f"RFP12 {sum(r['group'] == 'RFP12' for r in scan)}), "
        f"other bacteria {sum(r['group'] == 'outside_random' for r in stats)}, "
        f"other Bacteroidota {sum(r['group'] == 'other_Bacteroidota_random' for r in stats)}")
    readings = [c for c in stats[0] if c.startswith(("two_turn_", "page_cutoffs"))]
    say("reading: scan set = Bacteroidales + RFP12 | Prevotella | genera | other bacteria | "
        "other Bacteroidota | page's 17 | page's 4")
    for rd in readings:
        hit = [r for r in scan if r[rd] == "1"]

        def n(group):
            r = summ[("main", rd, group)]
            return f"{r['pass']} of {r['genomes']}"
        say(f"  {rd}: {len(hit)} ({100 * len(hit) / len(scan):.1f}%) = "
            f"{sum(r['group'] == 'Bacteroidales' for r in hit)} + {sum(r['group'] == 'RFP12' for r in hit)}"
            f" | {sum(r['genus'] == 'Prevotella' for r in hit)}"
            f" | {len({r['genus'] for r in hit})}"
            f" | {n('outside_random')} | {n('other_Bacteroidota_random')}"
            f" | {n('page_periodic_17')} | {n('page_nonperiodic_4')}")
    say(f"Prevotella genomes in the scan set: {sum(r['genus'] == 'Prevotella' for r in scan)}; "
        f"genera in the scan set: {len({r['genus'] for r in scan})}")
    say("reading two_turn_z8 under each variant (scan set | other bacteria | other Bacteroidota | page's 17):")
    for v in dict.fromkeys(k[0] for k in summ):
        say(f"  {v}: {summ[(v, 'two_turn_z8', 'scan_set')]['pass']} | "
            f"{summ[(v, 'two_turn_z8', 'outside_random')]['pass']} | "
            f"{summ[(v, 'two_turn_z8', 'other_Bacteroidota_random')]['pass']} | "
            f"{summ[(v, 'two_turn_z8', 'page_periodic_17')]['pass']}")
    hit = [r for r in scan if r["two_turn_z8"] == "1"]
    near21 = sum(20.85 <= float(r["p2"]) < 21.35 for r in hit)
    near22 = sum(21.65 <= float(r["p2"]) < 22.25 for r in hit)
    say(f"best two-turn period of the {len(hit)} genomes (two_turn_z8): "
        f"{near21} within 20.85-21.35 bp, {near22} within 21.65-22.25 bp, {len(hit) - near21 - near22} elsewhere")
    say("largest z2_long outside the two orders: "
        + ", ".join(f"{g} {max(float(r['z2_long']) for r in stats if r['group'] == g):.1f}"
                    for g in ("outside_random", "other_Bacteroidota_random")))
    for r in stats:
        if r["page_role"] == "page_periodic_reference" and r["two_turn_z8"] == "0":
            say(f"page reference genome that misses the main reading: {r['accession']} {r['species']}, "
                f"period {r['p2']}, z2_long {float(r['z2_long']):.1f}, ratio2 {float(r['ratio2']):.2f}")
    ex = next(r for r in stats if r["accession"] == "GCF_000163055.2")
    say(f"page's example genome GCF_000163055.2: period {ex['p2']}, z2_long {float(ex['z2_long']):.1f}")
    say("no-signal simulation: " + "; ".join(f"{r['quantity']} {r['value']}"
                                             for r in table(res / "null_sim_summary.tsv")))
    coh = table(res / "coherence.tsv")
    ex = next(r for r in coh if r["accession"] == "GCF_000163055.2")
    say(f"half-distance in GCF_000163055.2: one-turn {ex['half_distance_one_turn_bp']} bp, "
        f"two-turn {ex['half_distance_two_turn_bp']} bp")
    prev = [r for r in coh if r["role"] == "page_periodic_reference" and r["species"].startswith("Prevotella")]
    for col in ("half_distance_one_turn_bp", "half_distance_two_turn_bp"):
        v = sorted(float(r[col]) for r in prev if r[col] != "nan")
        say(f"  {col}, the page's {len(prev)} Prevotella references: {len(v)} measured, "
            f"min {v[0]:.0f}, median {statistics.median(v):.0f}, max {v[-1]:.0f}")

    # ---------------------------------------------------------------- part 2
    say("")
    say("PART 2: SNPs")
    slopes = table(res / "species_slopes.tsv")
    info = {(r["species"], r["variant"]): r for r in table(res / "species_info.tsv")}
    gate = {(r["species"], r["variant"], r["site_class"], r["model"], r["component"]): r
            for r in table(res / "species_gate.tsv")}

    def row(sp, variant, cls, subset, model, scale, comp, rows=slopes):
        for r in rows:
            if (r["species"], r["variant"], r["site_class"], r["snp_subset"], r["model"], r["scale"],
                    r["component"]) == (sp, variant, cls, subset, model, scale, comp):
                return r
        return None

    species = sorted({(r["role"], r["species"]) for r in slopes}, key=lambda x: (x[0] != "periodic", x[1]))
    say("species | genomes | period | silent SNPs | % better | slope as worded (95%) | control | "
        "frequency-weighted | top value | two-turn wave usable (split-half z)")
    for role, sp in species:
        i = info[(sp, "main")]
        a = row(sp, "main", "silent", "all", "adjusted", "major_allele", "whole")
        c = row(sp, "main", "silent", "all", "adjusted", "major_allele", "control_whole")
        w = row(sp, "main", "silent", "all", "adjusted", "frequency_weighted", "whole")
        g2 = gate[(sp, "split_half", "silent", "adjusted", "two_turn")]
        g0 = gate[(sp, "split_half", "silent", "adjusted", "whole")]
        say(f"  {role} | {sp} | {i['genomes']} | {float(i['p2']):.2f} ({i['period_from']}; scan z two-turn "
            f"{float(i['z2_long']):.1f}, one-turn {float(i['z1_free']):.1f}) | {a['snps']} | "
            f"{a['pct_better']} | {a['slope']} ({a['lo']} to {a['hi']}) | {c['slope']} ({c['lo']} to {c['hi']}) | "
            f"{w['slope']} ({w['lo']} to {w['hi']}) | {a['ceiling']} | "
            f"whole {g0['usable']} ({g0['split_calib_z']}), two-turn {g2['usable']} ({g2['split_calib_z']})")
    per = [sp for role, sp in species if role == "periodic"]
    say(f"genomes per periodic species: {min(int(info[(s, 'main')]['genomes']) for s in per)} to "
        f"{max(int(info[(s, 'main')]['genomes']) for s in per)}; "
        f"silent SNPs in all: {sum(int(row(s, 'main', 'silent', 'all', 'adjusted', 'major_allele', 'whole')['snps']) for s in per)}; "
        f"period from the two-turn peak in {sum(info[(s, 'main')]['period_from'] == 'two_turn_peak' for s in per)} of {len(per)}")

    off = [sp for sp in per
           if float(row(sp, "main", "silent", "all", "adjusted", "major_allele", "control_whole")["lo"]) > 0
           or float(row(sp, "main", "silent", "all", "adjusted", "major_allele", "control_whole")["hi"]) < 0]
    say(f"periodic species whose own control interval leaves out zero: {len(off)} of {len(per)} ({', '.join(off)})")
    g2 = sorted((float(gate[(sp, "split_half", "silent", "adjusted", "two_turn")]["split_calib_z"]), sp) for sp in per)
    say("two-turn wave, split-half z below 5: " + ", ".join(f"{sp} {z:.1f}" for z, sp in g2 if z < 5))
    pooled = table(res / "pooled_slopes.tsv")

    def pool(variant, cls, subset, model, scale, comp, group="periodic_17"):
        for r in pooled:
            if (r["variant"], r["site_class"], r["snp_subset"], r["model"], r["scale"], r["component"],
                    r["group"]) == (variant, cls, subset, model, scale, comp, group):
                if not r["pooled"]:
                    return f"no usable species ({r['gated_out']} left out)"
                return (f"{float(r['pooled']):.2f} ({float(r['lo']):.2f} to {float(r['hi']):.2f}) "
                        f"[{r['species']} species, {r['gated_out']} left out, {r['positive']} clearly "
                        f"positive, {r['negative']} clearly negative, median % better "
                        f"{r['median_pct_better']}, median top value {float(r['median_ceiling']):.2f}]")
        return "not run"

    say("pooled slopes, periodic species (as worded / frequency-weighted):")
    for label, cls, subset, model in (
            ("silent, adjusted", "silent", "all", "adjusted"), ("silent, plain", "silent", "all", "plain"),
            ("intergenic, adjusted", "intergenic", "all", "adjusted"),
            ("intergenic, plain", "intergenic", "all", "plain"),
            ("fourfold silent, plain", "fourfold", "all", "plain"),
            ("silent A/T and C/G SNPs, plain", "silent", "AT_or_CG", "plain")):
        for comp in ("whole", "control_whole", "two_turn", "control_two_turn", "one_turn", "control_one_turn"):
            say(f"  {label}, {comp}: {pool('main', cls, subset, model, 'major_allele', comp)} / "
                f"{pool('main', cls, subset, model, 'frequency_weighted', comp)}")
    say("by frequency of the major allele (silent, plain, as worded; whole / control):")
    for subset in ("major_50_70", "major_70_85", "major_85_100"):
        say(f"  {subset}: {pool('main', 'silent', subset, 'plain', 'major_allele', 'whole')} / "
            f"{pool('main', 'silent', subset, 'plain', 'major_allele', 'control_whole')}")
    say("variants (silent, adjusted, whole; as worded / frequency-weighted / control as worded):")
    for v in dict.fromkeys(r["variant"] for r in pooled):
        model = "plain" if v == "calib_by_pair" else "adjusted"
        say(f"  {v}: {pool(v, 'silent', 'all', model, 'major_allele', 'whole')} / "
            f"{pool(v, 'silent', 'all', model, 'frequency_weighted', 'whole')} / "
            f"{pool(v, 'silent', 'all', model, 'major_allele', 'control_whole')}")
    say("nonperiodic species (silent, adjusted, as worded): "
        f"whole {pool('main', 'silent', 'all', 'adjusted', 'major_allele', 'whole', 'nonperiodic_4')}; "
        f"one-turn {pool('main', 'silent', 'all', 'adjusted', 'major_allele', 'one_turn', 'nonperiodic_4')}; "
        f"two-turn {pool('main', 'silent', 'all', 'adjusted', 'major_allele', 'two_turn', 'nonperiodic_4')}")
    say("the page's criterion (pooled slope, silent, adjusted, whole pattern, at least 0.45):")
    for r in table(res / "criterion.tsv"):
        if r["variant"] == "main":
            say(f"  {r['scale']}, {r['group']}: {r['pooled_slope']} ({r['lo']} to {r['hi']}), "
                f"{r['species']} species, met: {r['met']}")

    sim = table(res / "decay_sim_summary.tsv")
    say("known-answer control, periodic species (as worded / frequency-weighted; median % better):")
    for scenario in ("old_letter_follows", "no_relation"):
        for cls in ("silent", "intergenic"):
            for comp in ("whole", "control_whole", "two_turn", "one_turn"):
                got = {r["scale"]: r for r in sim
                       if (r["scenario"], r["role"], r["site_class"], r["model"], r["component"])
                       == (scenario, "periodic", cls, "adjusted", comp)}
                a, w = got["major_allele"], got["frequency_weighted"]
                say(f"  {scenario}, {cls}, adjusted, {comp}: "
                    f"{float(a['pooled']):.2f} ({float(a['lo']):.2f} to {float(a['hi']):.2f}) / "
                    f"{float(w['pooled']):.2f} ({float(w['lo']):.2f} to {float(w['hi']):.2f}); "
                    f"{a['median_pct_better']}%; median top value {float(a['median_ceiling']):.2f}")
    say("known-answer control by frequency of the major allele (silent, plain, as worded, whole):")
    simrows = table(res / "decay_sim_slopes.tsv")
    for subset in ("major_50_70", "major_70_85", "major_85_100"):
        for scenario in ("old_letter_follows", "no_relation"):
            d = [r for r in simrows
                 if (r["scenario"], r["role"], r["site_class"], r["snp_subset"], r["model"], r["scale"],
                     r["component"]) == (scenario, "periodic", "silent", subset, "plain", "major_allele", "whole")
                 and float(r["se"]) > 0]
            p, se, _ = F.random_effects([float(r["slope"]) for r in d], [float(r["se"]) for r in d])
            say(f"  {subset}, {scenario}: {p:.2f} ({p - 1.96 * se:.2f} to {p + 1.96 * se:.2f}) [{len(d)} species]")
    part3(res, say)
    (res / "summary.txt").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
