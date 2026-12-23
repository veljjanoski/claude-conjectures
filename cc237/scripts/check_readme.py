"""Check the README's key numbers against the raw result tables.

Recomputes each number from the tables in results/ (not from summary.txt, and
with its own pooling code, not pool_slopes.py), formats it as the README
does, and reports any that the README does not contain.

Usage, from the cc237 folder:
    python -I scripts/check_readme.py
"""
import csv, math, statistics, sys, re
R = 'results/'
def T(f): return list(csv.DictReader(open(R + f, newline=''), delimiter='\t'))
readme = open('README.md', encoding='utf-8').read().replace('−', '-').replace('\n', ' ')
readme = re.sub(r'\s+', ' ', readme)
checks = []
def need(text, why): checks.append((text, why, text in readme))
def comma(n): return f'{n:,}'
def dl(est, se):
    w = [1 / s ** 2 for s in se]; sw = sum(w)
    fixed = sum(a * b for a, b in zip(w, est)) / sw
    q = sum(a * (b - fixed) ** 2 for a, b in zip(w, est)); k = len(est)
    tau2 = max(0.0, (q - (k - 1)) / (sw - sum(a * a for a in w) / sw)) if k > 1 else 0.0
    v = [1 / (s ** 2 + tau2) for s in se]; sv = sum(v)
    p = sum(a * b for a, b in zip(v, est)) / sv; e = sv ** -0.5
    return p, p - 1.96 * e, p + 1.96 * e
def iv(p, lo, hi, dash='–'):
    f = lambda x: f'{x:.2f}'.replace('-0.00', '0.00')
    if lo < 0: return f'{f(p)} ({f(lo)} to {f(hi)})'
    return f'{f(p)} ({f(lo)}{dash}{f(hi)})'
# ---- scan
g = T('genome_stats.tsv')
scan = [r for r in g if r['group'] in ('Bacteroidales', 'RFP12')]
need(comma(len(scan)), 'scan genomes')
for rd in ('two_turn_z8', 'page_cutoffs', 'page_cutoffs_and_third', 'two_turn_z8_both_halves', 'two_turn_z8_not_21.0', 'two_turn_z4'):
    need(f'| {sum(r[rd] == "1" for r in scan)} |', 'reading ' + rd)
hit = [r for r in scan if r['two_turn_z8'] == '1']
need(f'| {sum(r["group"] == "Bacteroidales" for r in hit)} |', 'Bacteroidales'); need(f'| {sum(r["group"] == "RFP12" for r in hit)} |', 'RFP12')
need(f'| {sum(r["genus"] == "Prevotella" for r in hit)} |', 'Prevotella'); need(f'| {len({r["genus"] for r in hit})} |', 'genera')
need(f'{100 * len(hit) / len(scan):.1f}%', 'percent')
for grp, n in (('outside_random', '1,000'), ('other_Bacteroidota_random', '500')):
    rows = [r for r in g if r['group'] == grp]
    need(f'| {n} | {sum(r["two_turn_z8"] == "1" for r in rows)} |', grp); assert comma(len(rows)) == n
ref = [r for r in g if r['page_role'] == 'page_periodic_reference']
need(f'{sum(r["two_turn_z8"] == "1" for r in ref)} of {len(ref)}', 'references pass')
non = [r for r in g if r['page_role'] == 'page_nonperiodic_control']
need(f'{sum(r["two_turn_z8"] == "1" for r in non)} of {len(non)}', 'nonperiodic pass')
a = sum(20.85 <= float(r['p2']) < 21.35 for r in hit); b = sum(21.65 <= float(r['p2']) < 22.25 for r in hit)
need(f'{a} have their best period at 20.85–21.35 bp and {b} at 21.65–22.25 bp; {len(hit) - a - b} lie elsewhere', 'clusters')
ss = {(r['variant'], r['reading'], r['group']): int(r['pass']) for r in T('scan_summary.tsv')}
v = lambda name: ss[(name, 'two_turn_z8', 'scan_set')]
need(f'{min(v("detrend_87"), v("detrend_21"), v("no_codon_smoothing"))} to {max(v("detrend_87"), v("detrend_21"), v("no_codon_smoothing"))} with other detrending', 'variant range')
need(f'{v("band_21_22")} with the period limited', 'band'); lc = [v(x) for x in ('class_W', 'class_R', 'class_K', 'letter_A', 'letter_C', 'letter_G', 'letter_T')]
need(f'{min(lc)} to {max(lc)} when a single letter', 'letter variants')
ns = T('null_sim.tsv'); z = [float(r['z2_long']) for r in ns]
need(f'| {len(ns)} | {sum(r["two_turn_z8"] == "1" for r in ns)} |', 'null pass'); need(f'mean {statistics.mean(z):.1f} and largest value {max(z):.1f}', 'null z')
need(f'{sum(x > 4 for x in z)} of {len(ns)} are above 4, and {sum(r["two_turn_z4"] == "1" for r in ns)} pass', 'null z4')
co = T('coherence.tsv'); ex = next(r for r in co if r['accession'] == 'GCF_000163055.2')
need(f'{comma(int(ex["half_distance_one_turn_bp"]))} bp here and the two-turn wave every {comma(int(ex["half_distance_two_turn_bp"]))} bp', 'coherence example')
pv = [r for r in co if r['role'] == 'page_periodic_reference' and r['species'].startswith('Prevotella')]
m1 = statistics.median(float(r['half_distance_one_turn_bp']) for r in pv); t2 = sorted(float(r['half_distance_two_turn_bp']) for r in pv)
need(f'{len(pv)} *Prevotella* reference genomes the medians are {m1:.0f} bp (one-turn) and {comma(int(statistics.median(t2)))} bp (two-turn), with two-turn values from {t2[0]:.0f} to {comma(int(t2[-1]))} bp', 'coherence medians')
# ---- SNPs
s = T('species_slopes.tsv')
gate = {(r['species'], r['site_class'], r['model'], r['component']): float(r['split_calib_z'])
        for r in T('species_gate.tsv') if r['variant'] == 'split_half'}
def sel(variant='main', cls='silent', sub='all', model='adjusted', scale='major_allele', comp='whole', role='periodic', rows=s, gated=True):
    out = [r for r in rows if (r['variant'], r['site_class'], r['snp_subset'], r['model'], r['scale'], r['component'], r['role']) == (variant, cls, sub, model, scale, comp, role)]
    base = comp.replace('control_', '')
    if gated: out = [r for r in out if gate[(r['species'], 'silent' if cls == 'fourfold' else cls, model, base)] >= 5]
    return out
def pooled(**kw):
    rows = sel(**kw); return dl([float(r['slope']) for r in rows], [float(r['se']) for r in rows]), rows
(p, lo, hi), rows = pooled()
need(iv(p, lo, hi), 'pooled silent adjusted'); need(f'{statistics.median(float(r["pct_better"]) for r in rows):.1f}%', 'pct better')
need(f'{sum(float(r["lo"]) > 0 for r in rows)} of {len(rows)}', 'clearly positive'); need(comma(sum(int(r['snps']) for r in rows)), 'silent SNPs')
(pw, low, hiw), _ = pooled(scale='frequency_weighted'); need(iv(pw, low, hiw), 'weighted')
(pc, loc, hic), crow = pooled(comp='control_whole'); need(iv(pc, loc, hic), 'control')
off = [r for r in crow if float(r['lo']) > 0 or float(r['hi']) < 0]; need(f'in {len(off)} of the 17', 'controls off zero')
(p1, lo1, hi1), _ = pooled(comp='one_turn'); need(iv(p1, lo1, hi1), 'one-turn'); need(f'{pooled(comp="one_turn", scale="frequency_weighted")[0][0]:.2f} weighted', 'one-turn weighted')
(p2, lo2, hi2), r2 = pooled(comp='two_turn'); need(iv(p2, lo2, hi2), 'two-turn'); need(f'{pooled(comp="two_turn", scale="frequency_weighted")[0][0]:.2f} weighted, in {len(r2)} species', 'two-turn weighted')
need(f'{sum(float(r["lo"]) > 0 for r in r2)} of the {len(r2)} scored', 'two-turn positive'); need(f'In {17 - len(r2)} of the 17 species the two-turn part falls below', 'two-turn gated out')
(pa, loa, hia), _ = pooled(sub='AT_or_CG', model='plain'); need(iv(pa, loa, hia) + f'; control {pooled(sub="AT_or_CG", model="plain", comp="control_whole")[0][0]:.2f}', 'AT/CG')
(pi, loi, hii), _ = pooled(cls='intergenic'); need(iv(pi, loi, hii) + f'; control {pooled(cls="intergenic", comp="control_whole")[0][0]:.2f}', 'intergenic')
(pp, lop, hip), _ = pooled(model='plain'); need(iv(pp, lop, hip), 'plain')
for sub, txt in (('major_50_70', '50–70%'), ('major_70_85', '70–85%'), ('major_85_100', 'above 85%')):
    real = pooled(sub=sub, model='plain')[0][0]
    d = T('decay_sim_slopes.tsv') if 'sim' not in globals() else sim
    sim = d
    rr = [r for r in sim if (r['scenario'], r['role'], r['site_class'], r['snp_subset'], r['model'], r['scale'], r['component']) == ('old_letter_follows', 'periodic', 'silent', sub, 'plain', 'major_allele', 'whole') and float(r['se']) > 0]
    made = dl([float(r['slope']) for r in rr], [float(r['se']) for r in rr])[0]
    need(f'| {real:.2f} | {made:.2f} | {real / made:.1f} |', 'frequency bin ' + sub)
for sc in ('old_letter_follows', 'no_relation'):
    cell = []
    for scale in ('major_allele', 'frequency_weighted'):
        rr = [r for r in sim if (r['scenario'], r['role'], r['site_class'], r['snp_subset'], r['model'], r['scale'], r['component']) == (sc, 'periodic', 'silent', 'all', 'adjusted', scale, 'whole') and float(r['se']) > 0]
        cell.append(iv(*dl([float(r['slope']) for r in rr], [float(r['se']) for r in rr])))
    need(' | '.join(cell), 'known-answer ' + sc)
for variant, model in (('flank_80', 'adjusted'), ('flank_300', 'adjusted'), ('called_90', 'adjusted'), ('dereplicated', 'adjusted'), ('isolated', 'adjusted'), ('calib_by_pair', 'plain'), ('split_half', 'adjusted')):
    a = pooled(variant=variant, model=model)[0][0]; b = pooled(variant=variant, model=model, scale='frequency_weighted')[0][0]; c = pooled(variant=variant, model=model, comp='control_whole')[0][0]
    need(f'| {a:.2f} / {b:.2f} | {c:.2f} |'.replace('-0.00', '0.00'), 'variant ' + variant)
a = pooled(cls='fourfold', model='plain')[0][0]; b = pooled(cls='fourfold', model='plain', scale='frequency_weighted')[0][0]; c = pooled(cls='fourfold', model='plain', comp='control_whole')[0][0]
need(f'| {a:.2f} / {b:.2f} | {c:.2f} |', 'fourfold')
one = lambda sp, comp='whole': next(r for r in s if (r['species'], r['variant'], r['site_class'], r['snp_subset'], r['model'], r['scale'], r['component']) == (sp, 'main', 'silent', 'all', 'adjusted', 'major_allele', comp))
for sp in ('Bacteroides fragilis', 'Bacteroides caccae', 'Prevotella copri_K'):
    r = one(sp); need(iv(float(r['slope']), float(r['lo']), float(r['hi'])), sp)
r = one('Prevotella copri_K', 'control_whole'); need(f'{float(r["slope"]):.2f}, {float(r["lo"]):.2f} to {float(r["hi"]):.2f}', 'copri_K control')
r = one('Porphyromonas pasteri', 'control_whole'); need(f'{float(r["slope"]):.2f}, {float(r["lo"]):.2f} to {float(r["hi"]):.2f}', 'pasteri control')
(pn, lon, hin), _ = pooled(comp='one_turn', role='nonperiodic'); need(iv(pn, lon, hin), 'nonperiodic one-turn pooled')
for variant, n_out in (('wrong_period_17', 15), ('wrong_period_26', 9)):
    rows = [r for r in s if (r['variant'], r['site_class'], r['snp_subset'], r['model'], r['scale'], r['component'], r['role']) == (variant, 'silent', 'all', 'adjusted', 'major_allele', 'whole', 'periodic')]
    wg = {r['species']: float(r['split_calib_z']) for r in T('species_gate.tsv') if (r['variant'], r['site_class'], r['model'], r['component']) == (variant, 'silent', 'adjusted', 'whole')}
    ok = [r for r in rows if wg[r['species']] >= 5]; assert 17 - len(ok) == n_out, (variant, len(ok))
    if variant == 'wrong_period_26':
        need(iv(*dl([float(r['slope']) for r in ok], [float(r['se']) for r in ok])), 'wrong 26 literal')
        rw = [r for r in s if (r['variant'], r['site_class'], r['snp_subset'], r['model'], r['scale'], r['component'], r['role']) == (variant, 'silent', 'all', 'adjusted', 'frequency_weighted', 'whole', 'periodic') and wg[r['species']] >= 5]
        need(iv(*dl([float(r['slope']) for r in rw], [float(r['se']) for r in rw])), 'wrong 26 weighted')
r = one('Bacteroides fragilis', 'control_whole'); need(f'{float(r["slope"]):.2f} ({float(r["lo"]):.2f} to {float(r["hi"]):.2f})', 'fragilis control')
r = one('Prevotella copri_B', 'one_turn'); need(f'{float(r["slope"]):.2f} ({float(r["lo"]):.2f} to {float(r["hi"]):.2f})', 'copri_B one-turn')
(pn, lon, hin), rn = pooled(comp='whole', role='nonperiodic'); need(iv(pn, lon, hin), 'nonperiodic whole pooled'); assert len(rn) == 3
key = ('old_letter_follows', 'main', 'silent', 'all', 'adjusted', 'major_allele', 'whole')
per = [r for r in sim if (r['scenario'], r['variant'], r['site_class'], r['snp_subset'], r['model'], r['scale'], r['component']) == key]
r = next(x for x in per if x['species'] == 'Bacteroides fragilis'); need(f'{float(r["slope"]):.2f} ({float(r["lo"]):.2f} to {float(r["hi"]):.2f})', 'fragilis known-answer')
v17 = [float(x['slope']) for x in per if x['role'] == 'periodic']; need(f'from {min(v17):.2f} to {max(v17):.2f}', 'known-answer per-species range')
need(f'clearly positive in {sum(float(r["lo"]) > 0 for r in sel(sub="AT_or_CG", model="plain"))} of 17 species', 'AT/CG positive')
need(f'in the same 17; clearly positive in {sum(float(r["lo"]) > 0 for r in sel(cls="intergenic"))}', 'intergenic positive')
need(f'{len({r["genus"] for r in hit})} against 26', 'genera in short')
# ---- outgroup tests (findings 10-14)
def iv3(p, lo, hi, d=3):
    f = lambda x: f'{x:.{d}f}'.replace('-0.' + '0' * d, '0.' + '0' * d)
    if lo < 0: return f'{f(p)} ({f(lo)} to {f(hi)})'
    return f'{f(p)} ({f(lo)}–{f(hi)})'
ot = T('outgroup_tests.tsv'); oi = [r for r in T('outgroup_info.tsv') if r['variant'] == 'main']
osim = T('outgroup_sim.tsv')
def orow(rows, variant, comp, test, scenario=None):
    return [r for r in rows if (r['variant'], r['component'], r['test']) == (variant, comp, test) and (scenario is None or r['scenario'] == scenario)]
def opool(rows, variant, comp, test, scenario=None):
    rr = orow(rows, variant, comp, test, scenario)
    return dl([float(r['value']) for r in rr], [float(r['se']) for r in rr]), rr
E = math.exp
need(comma(sum(int(r['snps_in_class']) for r in oi)), 'fourfold SNPs'); need(comma(sum(int(r['snps_polarised']) for r in oi)), 'polarised')
need(comma(sum(int(r['fixed_differences']) for r in oi)), 'fixed differences')
for r in oi:
    sp = r['species']; g = lambda t, c='whole': next(x for x in ot if (x['species'], x['variant'], x['component'], x['test']) == (sp, 'main', c, t))
    a, b, c = g('freq_diff'), g('slope'), g('ln_mk')
    need(f'| {r["genomes"]} | {comma(int(r["snps_polarised"]))} | {iv3(*[float(a[k]) for k in ("value", "lo", "hi")])} | '
         f'{iv3(*[float(b[k]) for k in ("value", "lo", "hi")], d=2)} | {iv3(*[E(float(c[k])) for k in ("value", "lo", "hi")], d=2)} |', 'species row ' + sp)
(p_, lo_, hi_), rr = opool(ot, 'main', 'whole', 'freq_diff'); real_fd = iv3(p_, lo_, hi_); need('| ' + real_fd + ' |', 'pooled frequency difference')
need(f'8 of 8 (clearly in {sum(float(r["lo"]) > 0 for r in rr)})', 'species clearly positive'); assert all(float(r['value']) > 0 for r in rr)
real_sl = iv3(*opool(ot, 'main', 'whole', 'slope')[0], d=2); need(real_sl, 'pooled slope')
real_s0 = iv3(*opool(ot, 'main', 'whole', 'slope_no_error')[0], d=2)
p_, lo_, hi_ = opool(ot, 'main', 'control_whole', 'slope')[0]; need(f'{p_:.2f} ({lo_:.2f} to {hi_:.2f}) pooled'.replace('-0.00 (', '0.00 ('), 'pooled control slope')
cs = [float(r['value']) for r in orow(ot, 'main', 'control_whole', 'slope')]; need(f'{min(cs):.2f} to {max(cs):.2f} in the eight', 'control slope range')
real_mk = iv3(*[E(x) for x in opool(ot, 'main', 'whole', 'ln_mk')[0]], d=2); need(real_mk, 'pooled MK')
need(iv3(*[E(x) for x in opool(ot, 'main', 'control_whole', 'ln_mk')[0]], d=2), 'pooled control MK')
for v in ('main', 'first_outgroup_only', 'second_outgroup_only', 'next_outgroups', 'no_codon_check', 'with_singletons', 'dereplicated', 'silent', 'changes_at_cg', 'changes_to_gc', 'changes_to_at'):
    cell = []
    for t, d in (('freq_diff', 3), ('slope', 2), ('ln_mk', 2)):
        w, c = opool(ot, v, 'whole', t)[0][0], opool(ot, v, 'control_whole', t)[0][0]
        if t == 'ln_mk': w, c = E(w), E(c)
        cell.append((f'{w:.{d}f} / {c:.{d}f}').replace('/ -0.' + '0' * d, '/ 0.' + '0' * d))
    need('| ' + ' | '.join(cell) + ' |', 'outgroup variant ' + v)
mk = [E(float(r['value'])) for r in orow(ot, 'main', 'whole', 'ln_mk')]; need(f'the largest is {max(mk):.2f}', 'largest MK')
assert sum(float(r['value']) > 0.05 for r in rr) == 1 and sum(x > 1.5 for x in mk) == 0
for sc in ('decay', 'decay_outgroups_changed', 'decay_outgroups_noisy', 'decay_snps_shared', 'selection'):
    need(' | '.join([iv3(*opool(osim, 'main', 'whole', 'freq_diff', sc)[0]), iv3(*opool(osim, 'main', 'whole', 'slope_no_error', sc)[0], d=2),
                     iv3(*opool(osim, 'main', 'whole', 'slope', sc)[0], d=2), iv3(*[E(x) for x in opool(osim, 'main', 'whole', 'ln_mk', sc)[0]], d=2)]), 'known-answer row ' + sc)
need(' | '.join([real_fd, real_s0, real_sl, real_mk]), 'known-answer real row')
need(iv3(*opool(ot, 'main', 'whole', 'slope_error_disagreement')[0], d=2), 'slope, allowance from disagreement')
need(iv3(*opool(ot, 'main', 'whole', 'slope_error_10pct')[0], d=2), 'slope, allowance 10%')
need(f'gives {opool(osim, "main", "whole", "slope_error_10pct", "decay")[0][0]:.2f}', 'decay, allowance 10%')
p_, lo_, hi_ = opool(osim, 'main', 'control_whole', 'freq_diff', 'decay_snps_shared')[0]; need(f'({p_:.3f}, {lo_:.3f} to {hi_:.3f})', 'shared control')
p_, lo_, hi_ = opool(osim, 'main', 'control_whole', 'freq_diff', 'decay_outgroups_noisy')[0]; need(f'({p_:.3f}, {lo_:.3f}–{hi_:.3f})', 'noisy control')
dis = [float(r['snps_outgroups_disagree']) for r in oi]; need(f'{100 * min(dis):.0f}% to {100 * max(dis):.0f}% of the real SNPs', 'outgroup disagreement')
mono = {r['species']: (int(r['branch_first']) + int(r['branch_second']) + int(r['all_three_differ'])) / int(r['sites_compared']) for r in oi}
need(f'{100 * min(mono.values()):.0f}% to {100 * max(mono.values()):.0f}% of the positions that do not vary', 'outgroups differ at unvaried sites')
ds = {r['species']: float(r['directed_share']) for r in oi}; assert sum(v > 0.995 for v in ds.values()) == 5
need(f'{ds["Prevotella nanceiensis"]:.2f} in *P. nanceiensis*, {ds["Prevotella sp963644035"]:.2f} in *P. sp963644035* and {ds["Prevotella jejuni"]:.2f} in *P. jejuni*'.replace('P. jejuni', 'P. jejuni'), 'directed share')
s2 = T('outgroup_sim_section2.tsv')
for scale in ('major_allele', 'frequency_weighted'):
    r2 = [r for r in s2 if (r['scenario'], r['site_class'], r['snp_subset'], r['model'], r['scale'], r['component'], r['variant']) == ('selection', 'silent', 'all', 'adjusted', scale, 'whole', 'main')]
    assert len(r2) == 8; need(iv(*dl([float(r['slope']) for r in r2], [float(r['se']) for r in r2])), 'section 2 slope under selection, ' + scale)
    eight = {r['species'] for r in r2}
    rr8 = [r for r in sel(scale=scale) if r['species'] in eight]; assert len(rr8) == 8
    need(iv(*dl([float(r['slope']) for r in rr8], [float(r['se']) for r in rr8])), 'section 2 slope, real, same eight, ' + scale)
    d8 = [r for r in sim if (r['scenario'], r['variant'], r['site_class'], r['snp_subset'], r['model'], r['scale'], r['component']) == ('old_letter_follows', 'main', 'silent', 'all', 'adjusted', scale, 'whole') and r['species'] in eight]
    assert len(d8) == 8; need(iv(*dl([float(r['slope']) for r in d8], [float(r['se']) for r in d8])), 'section 2 slope, decay, same eight, ' + scale)
oia = T('outgroup_info.tsv')
need(f'({comma(sum(int(r["snps_polarised"]) for r in oia if r["variant"] == "changes_at_cg"))})', 'A/T and C/G SNPs')
rr = orow(ot, 'changes_at_cg', 'whole', 'freq_diff'); assert all(float(r['value']) > 0 for r in rr) and len(rr) == 8
need(f'above zero in all 8 species, clearly in {sum(float(r["lo"]) > 0 for r in rr)}', 'A/T C/G clearly positive')
need(f'reaches down to {E(opool(ot, "changes_at_cg", "whole", "ln_mk")[0][1]):.2f}', 'A/T C/G MK lower limit')
# finding 13: the six species with a directed share of at least 0.98
low = tuple(sp for sp, v in ds.items() if v < 0.975); assert len(low) == 2
def pool_drop(rows, variant, test, drop, scenario=None, comp='whole'):
    rr = [r for r in orow(rows, variant, comp, test, scenario) if r['species'] not in drop]
    return dl([float(r['value']) for r in rr], [float(r['se']) for r in rr])
need(iv3(*[E(x) for x in pool_drop(ot, 'main', 'ln_mk', low)], d=2), 'MK, six species, real')
need(iv3(*[E(x) for x in pool_drop(osim, 'main', 'ln_mk', low, 'decay')], d=2), 'MK, six species, decay')
need(iv3(*[E(x) for x in pool_drop(osim, 'main', 'ln_mk', low, 'decay_outgroups_changed')], d=2), 'MK, six species, worst case')
# finding 14
row = lambda src, sc: ' | '.join([iv3(*opool(src, 'main', 'whole', 'freq_diff', sc)[0]), iv3(*opool(src, 'first_outgroup_only', 'whole', 'freq_diff', sc)[0]),
                                  iv3(*opool(src, 'main', 'whole', 'slope_no_error', sc)[0], d=2), iv3(*opool(src, 'first_outgroup_only', 'whole', 'slope_no_error', sc)[0], d=2)])
need(row(ot, None), 'finding 14 pooled, real'); need(row(osim, 'decay_outgroups_noisy'), 'finding 14 pooled, noisy'); need(row(osim, 'decay_snps_shared'), 'finding 14 pooled, shared')
scs = ('decay_outgroups_changed', 'decay_outgroups_noisy', 'decay_snps_shared')
verdict = {}
for r in oi:
    sp = r['species']
    g = lambda rows, t, sc=None: next(x for x in orow(rows, 'main', 'whole', t, sc) if x['species'] == sp)
    cells, zs = [], {}
    for t, d in (('freq_diff', 3), ('slope_no_error', 2)):
        a = g(ot, t); cells.append(iv3(*[float(a[k]) for k in ("value", "lo", "hi")], d=d))
        for sc in scs:
            b = g(osim, t, sc); cells.append(f'{float(b["value"]):.{d}f}')
            zs[(t, sc)] = (float(a['value']) - float(b['value'])) / math.hypot(float(a['se']), float(b['se']))
    need('| ' + ' | '.join(cells) + ' |', 'finding 14 species row ' + sp)
    verdict[sp] = zs
draws = [osim, T('outgroup_sim_draw1.tsv'), T('outgroup_sim_draw2.tsv')]
short_name = {'Alloprevotella tannerae': 'A. tannerae', 'UBA6398 sp963660485': 'UBA6398 sp963660485'}
for r in oi:
    sp = r['species']; cnt = []
    for t in ('freq_diff', 'slope_no_error'):
        a = next(x for x in orow(ot, 'main', 'whole', t) if x['species'] == sp); k = 0
        for dr in draws:
            for sc in scs:
                b = next(x for x in orow(dr, 'main', 'whole', t, sc) if x['species'] == sp)
                k += (float(a['value']) - float(b['value'])) / math.hypot(float(a['se']), float(b['se'])) > 2
        cnt.append(k)
    name = short_name.get(sp, sp.replace('Prevotella ', 'P. '))
    need(f'| *{name}* | {cnt[0]} of 9 | {cnt[1]} of 9 |', 'nine comparisons, ' + sp)
zz, fd, sl, z1 = [], [], [], []
for dr in draws:
    for sc in scs[1:]:
        for t, keep in (('freq_diff', fd), ('slope_no_error', sl)):
            (a, alo, ahi), _ = opool(ot, 'main', 'whole', t); (b, blo, bhi), _ = opool(dr, 'main', 'whole', t, sc)
            keep.append(b); zz.append((a - b) / math.hypot((ahi - alo) / 3.92, (bhi - blo) / 3.92))
            (a, alo, ahi), _ = opool(ot, 'first_outgroup_only', 'whole', t); (b, blo, bhi), _ = opool(dr, 'first_outgroup_only', 'whole', t, sc)
            z1.append((a - b) / math.hypot((ahi - alo) / 3.92, (bhi - blo) / 3.92))
need(f'pooled frequency differences of {min(fd):.3f} to {max(fd):.3f}', 'draws, frequency difference'); need(f'pooled slopes of {min(sl):.2f} to {max(sl):.2f}', 'draws, slope')
need(f'{min(zz):.1f} to {max(zz):.1f} standard errors above them', 'draws, margin'); need(f'the margin is {min(z1):.1f} to {max(z1):.1f}', 'draws, margin with one outgroup')
assert max(fd) == fd[0] or max(fd) == fd[1]; assert max(sl) == sl[1]      # the draw shown is the highest
need(f'({100 * (1 - ds["Prevotella sp963644035"]):.0f}% and {100 * (1 - ds["Prevotella jejuni"]):.0f}%)', 'shares in short')
for v, words in (('main', '{:.1f} to {:.1f} standard errors of the difference above them'), ('first_outgroup_only', 'shrinks to {:.1f} to {:.1f} standard errors')):
    zz = []
    for t in ('freq_diff', 'slope_no_error'):
        (a, alo, ahi), _ = opool(ot, v, 'whole', t)
        for sc in scs[1:]:
            (b, blo, bhi), _ = opool(osim, v, 'whole', t, sc)
            zz.append((a - b) / math.hypot((ahi - alo) / 3.92, (bhi - blo) / 3.92))
    need(words.format(min(zz), max(zz)), 'pooled margin, ' + v)
rr = orow(ot, 'changes_at_cg', 'whole', 'ln_mk'); need(f'above 1 in {sum(float(r["value"]) > 0 for r in rr)} of the 8 species', 'A/T C/G MK species')
two = ('Prevotella jejuni', 'Prevotella nanceiensis')
need(iv3(*pool_drop(ot, 'main', 'slope_no_error', two), d=2), 'six species, real slope')
need(iv3(*pool_drop(osim, 'main', 'slope_no_error', two, 'decay_outgroups_noisy'), d=2), 'six species, noisy slope')
need(iv3(*pool_drop(osim, 'main', 'slope_no_error', two, 'decay_snps_shared'), d=2), 'six species, shared slope')
need(iv3(*pool_drop(ot, 'main', 'freq_diff', two)), 'six species, real frequency difference')
need(iv3(*pool_drop(osim, 'main', 'freq_diff', two, 'decay_outgroups_noisy')), 'six species, noisy frequency difference')
need(iv3(*pool_drop(osim, 'main', 'freq_diff', two, 'decay_snps_shared')), 'six species, shared frequency difference')
for t, word in (('slope_error_10pct', 'clearly positive in {} of the 8'), ('slope_error_25pct', 'clearly positive in {},')):
    need(iv3(*opool(ot, 'main', 'whole', t)[0], d=2), t); need(word.format(sum(float(r['lo']) > 0 for r in orow(ot, 'main', 'whole', t))), t + ' count')
need(f'{opool(osim, "main", "whole", "slope_error_10pct", "decay")[0][0]:.2f} and {opool(osim, "main", "whole", "slope_error_25pct", "decay")[0][0]:.2f}', 'decay with large allowances')
need(iv3(*opool(osim, 'main', 'control_whole', 'slope', 'decay_outgroups_noisy')[0], d=2).replace(' (', ', ').replace(')', ''), 'noisy control slope')
sh = next(float(r['snps_outgroups_disagree']) for r in T('outgroup_sim_info.tsv') if (r['species'], r['scenario'], r['variant']) == ('Prevotella intermedia', 'decay_snps_shared', 'main'))
rl = next(float(r['snps_outgroups_disagree']) for r in oi if r['species'] == 'Prevotella intermedia')
need(f'only {100 * sh:.0f}% of the real {100 * rl:.0f}%', 'intermedia shared disagreement')
bad = [c for c in checks if not c[2]]
for text, why, _ in bad: print('NOT IN README:', why, '->', text)
print(len(checks), 'checks,', len(bad), 'missing')
