# Independent re-run of Claude Conjecture #237

An independent computational check of one entry in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog:

> [#237](https://conjectures.claude.com/genome-gazing/237) — Weak selection or
> gene conversion may maintain a two-turn DNA sequence periodicity in some
> Bacteroidales

This repository is not affiliated with Anthropic. It re-runs the page's three
main analyses (the scan for the pattern, the test of whether common DNA
variants follow it, and the test with related species that the page's case
against simple decay rests on) with code written from the page's description,
not from the page's program. My background is software engineering, not
biology: the counts are reproducible, and the biological interpretation is
left to specialists.

**In short.** The scan broadly reproduces: the pattern is in a similar number
of genomes and in the same two groups (though spread over more genera, 41
against 26), and in almost no genome of the random samples from elsewhere.
In the variant test the more common letter fits the pattern slightly more
often than not (51.9% of the time, against the page's 52.3%), with a clearly
positive slope in all 17 species and a flat control when the species are
pooled. Whether the size of the slope reproduces cannot be settled. The page
reports 0.61; this re-run gets 0.42 on the page's literal wording and 0.70
with a frequency weighting that I added, and the page does not define its
scale. On the literal wording, 0.42 is just under the page's threshold of
0.45 (the interval includes it). It is also inside the 0.27–0.49 of the
page's mutation-only simulation, which the page ran at a diversity above any
it measured, and which may be on a different scale from this re-run's.

The page's third analysis also reproduces in direction, the slope in rough
size, and the third number (a ratio) about half as far above 1 as the page's.
It is the one the page's case against simple decay rests on: it uses related
species (outgroups) to tell which letter at a SNP is the new one. New letters
that improve the fit are more common than new letters that worsen it in all 8
species (clearly in 7). The selection slope is 1.51 (1.18–1.83) against the
page's 1.31 (1.14–1.49), and the out-of-phase control is flat (0.00, −0.17 to
0.17). The page's threshold for the pooled slope is met. Its threshold for
single species is met by 1 of the 8 here.

A known-answer control, with made-up SNPs in the real genomes, adds two
cautions. First, the McDonald–Kreitman ratio (1.19 here, 1.37 on the page)
comes out at 1.15 from decay alone in the worst case, when half of the
changes between species happened in the outgroups. By this re-run's estimate
only two species have a sizeable share of such changes (27% and 38%); the
estimate assumes a steady rate of change, which was not checked. Second, the
old letter can be identified wrongly. If wrong letters cause all of the
disagreement between the two outgroups, which is a harsh setting, decay alone
gives about a quarter of the real frequency difference and two-fifths to a
half of the real slope, and about three-quarters of the real slope when one
outgroup is used instead of two. Pooled, with two outgroups, the real signal
is clearly larger than this, in each of three random draws of the made-up
cases. Species by species it is clearly larger than the made-up decay cases
every time in one of the eight, most of the time in two more, more than half
the time in one, and seldom or never in four.

So on these numbers decay alone, with outgroups that can be trusted, does not
give the pooled result. In the forms of wrong old letters tried here, decay
alone gives clearly less than the real signal pooled and in three species,
not in each of the eight. Wrong letters that both outgroups share at
SNPs were not tested on their own. Whether the cause is selection for the pattern is not
settled by this re-run. The page's title names gene conversion as the
alternative, and the page lists codon context and a recently lost mutation
bias as other possible causes; of these, only a bias toward G and C letters
was checked here (finding 10), and the frequency difference and the slope
hold without it.

## Terms

- **One turn / two turns**: the DNA double helix makes one turn about every
  10.5 bp (base pairs, the letters of DNA). Two turns are 21–22 bp.
- **Periodicity**: letters that tend to repeat at a fixed spacing. Here: the
  same letter is slightly more likely 21–22 bp away than at other distances.
- **Harmonic**: a wave that fits a whole number of times into the main one.
  For a 21–22 bp pattern the second harmonic is the one-turn wave (about
  10.8 bp) and the third is about 7.2 bp.
- **Bacteroidales, RFP12**: two orders (large groups) of bacteria. RFP12
  belongs to a different phylum, Verrucomicrobiota. *Prevotella* is a genus of
  Bacteroidales.
- **GTDB**: the Genome Taxonomy Database, which names bacterial species and
  picks one representative genome for each.
- **z score**: how far a peak stands above the background, in units of the
  background's spread. Here the background is the same measurement at other
  periods.
- **SNP**: a position where genomes of one species carry two different
  letters (alleles). The **major allele** is the more common one.
- **Silent SNP**: a SNP inside a gene that does not change the protein.
  **Intergenic**: outside every gene.
- **Fit**: how well a letter suits the periodic pattern of the DNA around it.
- **Slope**: how strongly "being the major allele" goes with fit. 0 means not
  at all. 1 means as strongly as the letters at positions that do not vary.
- **Frequency-weighted slope**: this re-run's addition. Each SNP counts in
  proportion to how lopsided its two alleles are (finding 7 says why).
- **Out-of-phase control**: the same test with the pattern slid sideways by a
  quarter of its period, where it should predict nothing.
- **Outgroup**: a related species, used to tell which of two letters is the
  older one.
- **New letter** (derived allele): at a SNP, the letter the outgroups do not
  carry. The letter they carry is taken as the old (ancestral) one.
- **Fourfold site**: a position in a gene where any of the four letters gives
  the same protein.
- **Selection slope**: how strongly a new letter's frequency rises with the
  change in fit it brings. 0 is what decay alone predicts. 1 is what
  selection strong enough to explain the pattern by itself would give.
- **Fixed difference**: a position where all genomes of the species carry one
  letter and the outgroups carry another.
- **McDonald–Kreitman ratio**: (improving against worsening changes among
  fixed differences) divided by (the same among SNPs). 1 means no difference.
- **Gene conversion**: the copying of a stretch of DNA over the matching
  stretch of another copy. In many organisms it favours G and C letters over
  A and T, which can raise the frequency of a letter without selection.
- **Mutation bias**: some letter changes arising more often than others.
- **Codon context**: the letters next to a site within the gene's three-letter
  reading frame.
- **Pooled**: one value for all species together, allowing for real
  differences between species (a random-effects average, as on the page).

## Findings

**1. The scan finds the pattern again, in the same two groups.** The page's
count cannot be recomputed exactly, because the page does not define its
statistic, so the overlap with the page's 358 genomes cannot be checked
either. The right-hand column uses this re-run's main reading: the 21–22 bp
wave (best period between 20.5 and 22.5 bp), measured at distances of
300–1,100 bp, stands more than 8 background
spreads above other periods (z above 8), and is at least a quarter as large
there as at 60–250 bp.

| Quantity | Page | This re-run |
|---|---|---|
| Genomes scanned (Bacteroidales and RFP12) | 9,112 | 9,120 |
| Genomes with the 21–22 bp pattern | 358 (4%) | 423 (4.6%) |
| of them Bacteroidales | 349 | 413 |
| of them RFP12 | 9 | 10 |
| of them *Prevotella* | 207 | 179 |
| Genera with at least one such genome | 26 | 41 |
| The page's 17 "periodic" reference genomes that pass | n/a | 15 of 17 |
| The page's 4 "nonperiodic" reference genomes that pass | n/a | 0 of 4 |

Of the two reference genomes that miss, one has a z score of 7.9 and the
other keeps 0.24 of its size instead of a quarter; all 17 pass at z above 4.
Other readings of the page's cutoffs give other counts:

| Reading | Genomes in the scan set |
|---|---|
| Main reading (above) | 423 |
| The stronger of the one-turn and two-turn waves above z 8, two-turn above z 4 | 543 |
| The same, and the third harmonic above z 4 | 286 |
| Main reading, and visible in each of two separate halves of the genome | 409 |
| Main reading, leaving out periods within 0.05 bp of 21.0 bp | 384 |
| Two-turn wave above z 4 only | 878 |

Changes to the measurement itself move the main-reading count as well: 395
to 437 with other detrending or without codon averaging, 262 with the period
limited to 21.0–22.0 bp, and 193 to 290 when a single letter or a class of
letters is followed instead of all four.

The page says that 275 further genomes were left out for weak odd harmonics
or a 10.50-bp period. Its 358 lies inside the range above; which reading it
corresponds to cannot be told.

**2. The pattern is almost absent from random samples of other genomes.**
These controls were measured with the same code.

| Control | Genomes | Pass the main reading |
|---|---|---|
| Random species from all other bacteria | 1,000 | 0 |
| Random species from other orders of the same phylum (Bacteroidota) | 500 | 1 |
| Random sequences with no periodicity, same sizes and letter frequencies | 498 | 0 |

In the random sequences the z score has mean 1.5 and largest value 5.2, so a
cutoff of 8 is well clear of chance and a cutoff of 4 is not (12 of 498 are
above 4, and 7 pass the z-above-4 reading). The z score is higher than a
textbook z because it is the best of several nearby periods. The random
sequences have no genes; the real genomes from other groups are the control
for that.

**3. The periods fall into two clusters.** Of the 423 genomes, 129 have their
best period at 20.85–21.35 bp and 267 at 21.65–22.25 bp; 27 lie elsewhere.
The page reports one range, 21–22 bp. Three of the page's own 17 species are
in the lower cluster, and one (*Porphyromonas pasteri*, 22.45 bp) is in
neither.

**4. How far the pattern stays in step.** The page: "coherence halving every
1.0–1.2 kb in one *Prevotella* genome", without naming the genome or the
measure. The page's example sequence, NC_022111.1, belongs to assembly
GCF_000163055.2. In that assembly the one-turn wave halves every 1,239 bp
here and the two-turn wave every 3,450 bp. Across the page's 13 *Prevotella*
reference genomes the medians are 833 bp (one-turn) and 2,531 bp (two-turn),
with two-turn values from 824 to 7,160 bp. The page's figure is of the same
order; which wave it measured is not known.

**5. The major allele fits the pattern slightly more often than not, in all
17 species; the pooled control is flat.** The same 17 species as the page,
with up to 60 genomes each (9 to
60 were used), and 1,453,842 silent SNPs in all.

| Quantity | Page | This re-run |
|---|---|---|
| SNPs where the better-fitting allele is the major one (median of 17 species) | 52.3% | 51.9% |
| Pooled slope, silent SNPs | 0.61 (0.56–0.66) | 0.42 (0.37–0.47) on the page's wording; 0.70 (0.64–0.75) frequency-weighted |
| Out-of-phase control | 0.03 | 0.00 (−0.02 to 0.01) |
| Species with a clearly positive slope | at least 16 of 17 | 17 of 17 |
| One-turn part of the pattern alone | 0.61 | 0.41 (0.36–0.46); 0.68 weighted |
| Two-turn part alone | 0.63 | 0.50 (0.42–0.59); 0.80 weighted, in 10 species¹ |
| Species where the two-turn part is clearly positive | 12 of 17 | 8 of the 10 scored¹ |
| A/T and C/G SNPs only | "remained above" the simulation and the control | 0.44 (0.38–0.50); control 0.02; clearly positive in 10 of 17 species |
| Mutation-only simulation | 0.27–0.49, "at a diversity (θ = 0.15) above any measured" | not re-run³ |
| Intergenic SNPs | 0.60, control 0.04, in 56 other species² | 0.46 (0.39–0.53); control −0.01, in the same 17; clearly positive in 15 |

¹ In 7 of the 17 species the two-turn part falls below this re-run's cutoff
for a usable pattern (fitted on one half of the genome, it must predict the
letters of the other half with z of at least 5; four of the seven have z of
3.3–4.3). They are left out of the two-turn rows.

² A different species set, which was not re-run.

³ On the page's wording, this re-run's 0.42 and 0.44 lie inside that range
and not above it, as the page's slopes do. The page's simulation was run at a
diversity above any it measured, and its scale may differ from this re-run's,
so this comparison is indicative only.

Slopes are after adjustment for neighbouring letters and gene composition,
except the A/T and C/G row. Without adjustment the pooled slope is 0.42
(0.37–0.48). Each species' own interval comes from resampling 50-kb blocks;
pooled intervals are the pooled value plus or minus 1.96 standard errors.

Species by species the control is less clean than pooled: in 3 of the 17 the
control's own interval leaves out zero, clearly so only in *Porphyromonas
pasteri* (0.23, 0.05 to 0.41).

**6. The page's threshold is narrowly missed on the page's wording and met
on the weighted scale.** The page set in
advance "a slope of at least 0.45 after adjustment for neighboring bases and
gene composition".

| Scale | Pooled slope | At least 0.45 |
|---|---|---|
| The page's wording (is the allele the major one?) | 0.42 (0.37–0.47) | no (the interval includes 0.45) |
| Frequency-weighted, added here (finding 7) | 0.70 (0.64–0.75) | yes |

The page's 0.61 lies between the two. Its interval (0.56–0.66) does not
overlap the first and overlaps the second only at its edge.

**7. In these 17 species, simple decay gives a slope near 0.5 on the page's
wording, not 1.** The page says "selection alone should give a slope of 1, as would a
decaying periodicity". A known-answer control shows what this method returns
for decay. The real genomes, genes and alignments were kept, and the real
SNPs were replaced by made-up ones whose old letter is the genome's own (so
it follows the pattern) and whose new letter does not depend on the pattern.

| | Page's wording | Frequency-weighted |
|---|---|---|
| Made-up SNPs, old letter follows the pattern | 0.51 (0.47–0.55) | 0.91 (0.87–0.95) |
| Made-up SNPs, no relation between frequency and fit | −0.02 (−0.04 to 0.01) | −0.03 (−0.07 to 0.01) |
| Real SNPs | 0.42 (0.37–0.47) | 0.70 (0.64–0.75) |

The reason is that the major allele is not always the older one. A SNP whose
major allele is in 60% of genomes says little about which letter is older;
one at 95% says a lot. The frequency-weighted form gives each SNP a weight
for that, and tops out near 1. The value on the page's wording depends on
the mix of allele frequencies: species by species it runs from 0.38 to 0.80.
Whether the page's 0.61 is on one of these scales cannot be told from the
page.

This slope also does not tell selection from decay. In the eight species of
finding 10, made-up SNPs under selection with a true selection slope of 1
(the control of finding 12) give 0.55 (0.51–0.59) on the page's wording and
0.93 (0.88–0.98) frequency-weighted. Made-up SNPs under decay give 0.49
(0.44–0.53) and 0.86 (0.82–0.90) in the same eight species, and the real SNPs
0.46 (0.40–0.52) and 0.76 (0.68–0.85).

The real SNPs fall short of the known-answer value, and by more at middling
frequencies (page's wording, no adjustment):

| Major allele in | Real SNPs | Made-up SNPs, old letter follows | Ratio |
|---|---|---|---|
| 50–70% of genomes | 0.11 | 0.20 | 0.6 |
| 70–85% | 0.34 | 0.52 | 0.7 |
| above 85% | 0.64 | 0.80 | 0.8 |

This re-run does not explain the shortfall. Over all SNPs the real value is
about four-fifths of the made-up one (0.42 of 0.51; 0.70 of 0.91), but the
real and made-up SNPs do not have the same mix of frequencies, so that single
ratio is rough.

**8. One species without the two-turn pattern gives a positive slope.** The
page's one-turn slope (0.61) is as large as its two-turn slope (0.63), and
the same holds here. In *Bacteroides fragilis*, one of the page's four
"nonperiodic" species, the slope is 0.58 (0.32–0.86), with a control of −0.20
(−0.48 to 0.05). Its pattern is a one-turn wave that is usable only at short
range: it predicts the other half of the genome well, but shows no peak at
300–1,100 bp in the scan. The other three species give no support: *B.
caccae* 0.51 (−0.14 to 1.09); *P. copri_K* 0.08 (−0.34 to 0.47), with a
control clearly off zero (−0.62, −1.06 to −0.24); and in *P. copri_B* the
whole pattern is not usable and its one-turn part gives −0.23 (−0.85 to
0.31). Pooled, the slope is 0.40 (0.06–0.74) for the whole pattern in the
three species where it is usable, and 0.26 (−0.11 to 0.63) for the one-turn
part in all four. The method is also less precise in this group: the
known-answer control of finding 7 returns 0.22 (−0.16 to 0.61) for *B.
fragilis*, against about 0.5 in the 17. So this is weak evidence, from one
species. The page does not report this test for these species.

**9. The result holds across the method choices tried.** Pooled slope at
silent SNPs on the page's wording, with the frequency-weighted value after
the slash:

| Variant | Pooled slope | Control |
|---|---|---|
| Main | 0.42 / 0.70 | 0.00 |
| Flanking DNA out to 80 bp instead of 150 | 0.42 / 0.70 | 0.00 |
| Flanking DNA out to 300 bp | 0.41 / 0.69 | 0.00 |
| Sites lined up in at least 90% of genomes instead of 50% | 0.42 / 0.69 | 0.00 |
| Near-identical genomes counted once | 0.41 / 0.70 | 0.00 |
| Only SNPs with no other variable position within 10 bp | 0.38 / 0.67 | 0.01 |
| One calibration per pair of letters (no adjustment) | 0.42 / 0.71 | 0.00 |
| Pattern fitted on half the genome, tested on the other half | 0.41 / 0.69 | −0.01 |
| Sites where all four letters are silent (no adjustment) | 0.42 / 0.72 | 0.01 |

**10. With outgroups, new letters that improve the fit are more common than
new letters that worsen it, in all eight species.** This is the page's third
analysis. At each fourfold SNP the two outgroups say which letter is new.
Each new letter either improves or worsens the fit, by an amount measured as
in finding 5.

| | Page | This re-run |
|---|---|---|
| Species in which improving new letters have the higher mean frequency (the half of SNPs that change fit most) | 8 of 8 | 8 of 8 (clearly in 7) |
| That difference in mean frequency, pooled | not given | 0.029 (0.014–0.044) |
| Selection slope, pooled | 1.31 (1.14–1.49) | 1.51 (1.18–1.83) |
| Out-of-phase control of the slope | −0.46 to 0.21 in four species | 0.00 (−0.17 to 0.17) pooled; −0.88 to 0.69 in the eight |
| McDonald–Kreitman ratio, pooled | 1.37 (1.22–1.54) | 1.19 (1.11–1.28) |
| Out-of-phase control of the ratio | not given | 1.00 (0.98–1.03) |

Species by species (frequencies are out of 1, after bringing every SNP to a
common sample of ten genomes):

| Species | Genomes | SNPs with a known new letter | Frequency difference | Selection slope | McDonald–Kreitman ratio |
|---|---|---|---|---|---|
| *Alloprevotella tannerae* | 27 | 22,822 | 0.012 (0.004–0.019) | 1.54 (0.79–2.26) | 1.13 (1.05–1.21) |
| *Prevotella intermedia* | 60 | 15,081 | 0.022 (0.011–0.033) | 1.09 (0.48–1.76) | 1.13 (1.00–1.28) |
| *P. jejuni* | 27 | 17,920 | 0.048 (0.036–0.058) | 2.03 (1.59–2.50) | 1.23 (1.16–1.30) |
| *P. melaninogenica* | 60 | 49,760 | 0.009 (0.003–0.015) | 0.79 (0.24–1.31) | 1.16 (0.87–1.60) |
| *P. melaninogenica_B* | 19 | 32,674 | 0.020 (0.013–0.026) | 1.71 (1.17–2.25) | 1.27 (1.05–1.52) |
| *P. nanceiensis* | 35 | 21,118 | 0.077 (0.066–0.088) | 1.76 (1.53–1.96) | 1.40 (1.31–1.51) |
| *P. sp963644035* | 34 | 10,571 | 0.030 (0.017–0.045) | 1.73 (0.66–2.90) | 1.10 (1.05–1.16) |
| *UBA6398 sp963660485* | 31 | 4,803 | 0.012 (−0.009 to 0.034) | 0.71 (−0.73 to 2.27) | 1.11 (1.01–1.22) |

In all, 393,941 fourfold SNPs, of which 174,749 have a new letter the two
outgroups agree on, and 56,393 fixed differences. The outgroups are two of
the outgroup genomes the page lists, chosen by a rule (Method notes); for *P.
intermedia* the rule picks the two the page names. One
control is clearly off zero: the out-of-phase slope of *A. tannerae*, −0.88
(−1.80 to −0.02).

The results hold across the choices tried (pooled; control after the slash):

| Variant | Frequency difference | Selection slope | McDonald–Kreitman ratio |
|---|---|---|---|
| Main | 0.029 / 0.000 | 1.51 / 0.00 | 1.19 / 1.00 |
| First outgroup alone | 0.032 / 0.000 | 1.49 / 0.00 | 1.19 / 1.02 |
| Second outgroup alone | 0.034 / 0.000 | 1.60 / 0.01 | 1.20 / 1.00 |
| Second and third outgroups (3 species have a third) | 0.023 / 0.001 | 1.51 / 0.05 | 1.24 / 1.01 |
| Outgroups need not match the rest of the codon | 0.029 / 0.000 | 1.47 / −0.02 | 1.19 / 1.01 |
| SNPs seen in a single genome included | 0.032 / 0.000 | 1.54 / −0.03 | 1.21 / 1.01 |
| Near-identical genomes counted once | 0.028 / 0.000 | 1.50 / 0.00 | 1.18 / 1.00 |
| All silent sites, not only fourfold | 0.024 / 0.002 | 1.33 / 0.05 | 1.17 / 1.00 |
| Only changes between A and T or between C and G | 0.021 / −0.001 | 1.93 / 0.09 | 1.10 / 1.01 |
| Only changes to G or C | 0.028 / −0.002 | 1.54 / −0.19 | 1.23 / 1.01 |
| Only changes to A or T | 0.022 / 0.002 | 1.10 / −0.01 | 1.23 / 0.98 |

The last three rows split the SNPs by the kind of letter change. A change
between A and T, or between C and G, leaves the number of G and C letters as
it is, so a bias toward G and C, whether from mutation or from gene
conversion, cannot act on it (a bias between A and T, or between C and G,
still could). The frequency difference and the slope hold in that row, on
fewer SNPs (41,452): the frequency difference is above zero in all 8 species,
clearly in 4. The ratio does not clearly hold there: its interval reaches
down to 1.00, and it is above 1 in 5 of the 8 species.

**11. The page's pooled threshold is met; its threshold for single species
is met by one species.** The page set, in advance, "a lower confidence limit
above 0.2" for the pooled slope: here the lower limit is 1.18. For single
species it set "a frequency difference above 0.05 or a McDonald-Kreitman
ratio above 1.5". Here the frequency difference is above 0.05 in one species
(*P. nanceiensis*, 0.077; *P. jejuni* is just under at 0.048) and the ratio
is above 1.5 in none (the largest is 1.40). The page does not say how many of
its species met this threshold. It also says "The separate frequency test
required a lower confidence limit above 0.5"; that sentence is not clear
enough to apply.

**12. A known-answer control: with outgroups that can be trusted and no
allowance for wrong old letters, the method returns about 0 for decay and
about 1 for selection.** The real genomes, genes, alignments and outgroups
were kept, and the real SNPs and fixed differences were replaced by made-up
ones in five ways. The table shows one random draw per species (finding 14
repeats three of the cases with two more draws). The slope is given twice:
without and with the allowance for wrongly identified old letters that the
main result uses (Method notes). Pooled over the eight species:

| Made-up SNPs | Frequency difference | Slope, no allowance for wrong old letters | Slope, with the allowance | McDonald–Kreitman ratio |
|---|---|---|---|---|
| Decay; outgroups always right | −0.004 (−0.008 to 0.000) | −0.20 (−0.42 to 0.02) | −0.56 (−1.03 to −0.08) | 1.01 (0.98–1.03) |
| Decay; half of the changes between species happened in the outgroups | 0.003 (−0.003 to 0.010) | 0.20 (−0.19 to 0.59) | −0.16 (−0.40 to 0.09) | 1.15 (1.06–1.24) |
| Decay; each outgroup shows the new letter at random | 0.008 (0.004–0.013) | 0.63 (0.19–1.08) | 0.37 (−0.25 to 0.98) | 0.99 (0.96–1.01) |
| Decay; SNPs shared with the outgroups | 0.008 (0.003–0.013) | 0.77 (0.20–1.34) | 0.42 (−0.40 to 1.25) | 0.97 (0.95–1.00) |
| Selection, true slope 1 | 0.015 (0.007–0.022) | 0.88 (0.64–1.13) | 0.66 (0.45–0.88) | 1.13 (1.04–1.23) |
| Real SNPs | 0.029 (0.014–0.044) | 1.61 (1.26–1.97) | 1.51 (1.18–1.83) | 1.19 (1.11–1.28) |

Three things follow. With outgroups that are always right, the method does
not turn decay into a positive result (the frequency difference is even
slightly below zero). The allowance for wrong old letters is a worst case and
over-corrects: it gives −0.56 for decay and 0.66 for a true slope of 1, so it
holds the real 1.51 down, not up. And the real slope is larger than the
made-up one under selection with slope 1. Neither the page nor this re-run
explains a slope above 1. The real frequency difference is larger too, but
that comparison is rougher: the made-up genomes have a somewhat weaker
pattern and another mix of frequencies.

**13. The McDonald–Kreitman ratio tells selection from decay only if the
fixed differences are read the right way round.** It is 1.15 under decay when
half of the changes between species happened in the outgroups, 1.13 under
selection, and 1.19 in the real genomes. The reason is that two outgroups
which agree with each other cannot say on which side a difference arose. If
it arose in the outgroups, the species' letter is the old one, and old
letters fit the pattern better (finding 7). "Half" is the worst case.
Assuming changes build up at a steady rate, the share of fixed differences
read the right way round is estimated at 1.00 in five of the species, 0.98 in
*P. nanceiensis*, 0.73 in *P. sp963644035* and 0.62 in *P. jejuni*. In the
six species at 0.98 or above, the real ratio pools to 1.20 (1.08–1.33),
against 1.01 (0.97–1.04) for made-up decay with every difference read the
right way round and 1.14 (1.01–1.29) in the worst case. So the ratio speaks
against decay if the steady-rate estimate is right, and says little if it is
not. That assumption was not checked here.

**14. Wrongly identified old letters can produce a signal of this kind. The
real one is clearly larger pooled, and in three single species, not in the
others.** The two outgroups disagree with each other at 14% to 30% of
the real SNPs. Part of that is only the outgroups differing from each other,
as they do at 2% to 30% of the positions that do not vary. But in *P.
melaninogenica* and *P. melaninogenica_B* they disagree ten times as often at
SNPs (24% and 30%) as elsewhere (2% and 3%), which is what shared variants or
exchanged DNA would look like. Two of the made-up cases of finding 12 are a
harsh version of this: each outgroup shows the new letter at random, or
carries a letter drawn from the species' own genomes, often enough to make
all of the real disagreement (in *P. intermedia* the second case reaches only
26% of the real 30%). Both are decay, with no selection.

Pooled over the eight species (slopes with no allowance):

| | Frequency difference, two outgroups | First outgroup alone | Slope, two outgroups | First outgroup alone |
|---|---|---|---|---|
| Real SNPs | 0.029 (0.014–0.044) | 0.032 (0.019–0.045) | 1.61 (1.26–1.97) | 1.64 (1.32–1.97) |
| Made-up, each outgroup shows the new letter at random | 0.008 (0.004–0.013) | 0.020 (0.015–0.024) | 0.63 (0.19–1.08) | 1.16 (0.95–1.37) |
| Made-up, SNPs shared with the outgroups | 0.008 (0.003–0.013) | 0.017 (0.011–0.023) | 0.77 (0.20–1.34) | 1.27 (0.86–1.69) |

With two outgroups the made-up cases give about a quarter of the real
frequency difference and two-fifths to a half of the real slope, and the real
values are 2.5 to 3.4 standard errors of the difference above them. With one
outgroup, wrong letters do more: the made-up frequency difference more than
doubles and the made-up slope reaches about three-quarters of the real one.
The real values hardly change, so their margin over the made-up ones shrinks
to 1.4 to 2.5 standard errors.

The made-up cases were drawn twice more with other random numbers. Over the
three draws the two cases give pooled frequency differences of 0.001 to 0.008
and pooled slopes of 0.33 to 0.77 with two outgroups (the draw shown is the
highest), and the real values are 2.5 to 5.4 standard errors above them. With
one outgroup the margin is 1.0 to 2.6.

Species by species, two outgroups, slopes with no allowance. The three
made-up columns are: half of the changes between species happened in the
outgroups (finding 12), each outgroup shows the new letter at random, and
SNPs shared with the outgroups. Each made-up value is one random draw and has
an interval of its own, not shown.

| Species | Frequency difference: real | half in outgroups | at random | shared | Slope: real | half in outgroups | at random | shared |
|---|---|---|---|---|---|---|---|---|
| *A. tannerae* | 0.012 (0.004–0.019) | −0.003 | 0.012 | 0.019 | 1.63 (0.89–2.33) | −0.42 | 1.79 | 2.33 |
| *P. intermedia* | 0.022 (0.011–0.033) | −0.002 | 0.011 | 0.015 | 1.20 (0.61–1.85) | −0.01 | 0.43 | 1.98 |
| *P. jejuni* | 0.048 (0.036–0.058) | 0.017 | 0.015 | 0.008 | 2.03 (1.59–2.50) | 1.09 | 0.86 | −0.10 |
| *P. melaninogenica* | 0.009 (0.003–0.015) | 0.001 | 0.010 | 0.004 | 0.80 (0.26–1.32) | −0.11 | 0.53 | 0.75 |
| *P. melaninogenica_B* | 0.020 (0.013–0.026) | −0.006 | 0.004 | 0.001 | 1.72 (1.18–2.26) | −0.23 | 0.26 | 0.03 |
| *P. nanceiensis* | 0.077 (0.066–0.088) | 0.007 | 0.004 | 0.010 | 1.95 (1.73–2.14) | 0.21 | 0.29 | 0.37 |
| *P. sp963644035* | 0.030 (0.017–0.045) | 0.023 | −0.007 | 0.003 | 2.30 (1.33–3.35) | 2.47 | −1.32 | 1.06 |
| *UBA6398 sp963660485* | 0.012 (−0.009 to 0.034) | 0.001 | 0.022 | 0.004 | 0.95 (−0.44 to 2.44) | 0.58 | 2.29 | 1.00 |

Call a real value clearly larger when it is more than two standard errors of
the difference above the made-up one. With three made-up cases and three
draws of each there are nine comparisons per species (all nine use the same
real value, so they are not nine separate confirmations). The real value is
clearly larger in this many of them:

| Species | Frequency difference | Slope |
|---|---|---|
| *P. nanceiensis* | 9 of 9 | 9 of 9 |
| *P. jejuni* | 9 of 9 | 6 of 9 |
| *P. melaninogenica_B* | 8 of 9 | 8 of 9 |
| *P. sp963644035* | 7 of 9 | 4 of 9 |
| *P. melaninogenica* | 2 of 9 | 3 of 9 |
| *A. tannerae* | 2 of 9 | 2 of 9 |
| *P. intermedia* | 2 of 9 | 1 of 9 |
| *UBA6398 sp963660485* | 0 of 9 | 0 of 9 |

So the real signal stands clear of every made-up case in *P. nanceiensis*.
In *P. melaninogenica_B* it does so in 8 of 9 comparisons on both measures,
and in *P. jejuni* always for the frequency difference and in 6 of 9 for the
slope. In *P. sp963644035* it does so more than half the time; there the
case with changes in the outgroups gave as much as the real genomes in one
draw of three (the one shown above) and about zero in the other two. In the
other four species the real value is usually above the made-up ones, but not
by enough to tell them apart.

Without *P. jejuni* and *P. nanceiensis*, the two species with the largest
signal, the real slope pools to 1.41 (0.98–1.83) against 0.75 (0.08–1.41) and
1.12 (0.31–1.93) for the two cases with unreliable outgroups, and the real
frequency difference to 0.017 (0.011–0.023) against 0.008 (0.002–0.014) and
0.008 (0.001–0.014): somewhat larger, with overlapping intervals.

Three further checks:

- With a larger allowance the pooled real slope stays above zero: 1.36
  (0.94–1.77) when the allowance is raised to what the outgroups'
  disagreement implies; 1.12 (0.56–1.67), clearly positive in 4 of the 8
  species, when it is at least 10% for every SNP; and 1.28 (0.55–2.01),
  clearly positive in 3, when it is at least 25%. These settings over-correct
  heavily: made-up decay gives −1.77 and −4.01. The allowance assumes that a
  wrong old letter is equally likely whatever the new letter's frequency,
  which shared variants would break.
- The two species with the largest signal (*P. nanceiensis* and *P. jejuni*)
  are not the two in which the outgroups look least reliable (*P.
  melaninogenica* and *P. melaninogenica_B*, with frequency differences of
  0.009 and 0.020).
- The out-of-phase control is flat in the real genomes, but that does not
  rule wrong letters out. In the made-up cases the control's frequency
  difference is flat in one (−0.001, −0.005 to 0.002) and slightly positive
  in the other (0.006, 0.001–0.010), where the control's slope is positive
  too (0.36, 0.06–0.66).

What this cannot rule out is a kind of wrong letter that was not made up
here, in particular one that both outgroups share.

**15. A second program gives the same counts.** It was written from a prose
specification of the first, without sight of its code, so it guards against
coding errors, not against wrong choices. It gives the same best period for
all 74 genomes it was run on. For four species it gives the same alignment in
every cell (210 million) and the same SNPs, and for two of them the same
slopes to four decimals: plain and adjusted, on the page's wording and
frequency-weighted. Its pooling of the 17 species' slopes gives the same
pooled values and intervals. For the outgroup tests it was run on two of the
eight species (*A. tannerae* and *UBA6398 sp963660485*): the same counts of
SNPs with a known new letter and of fixed differences, the same frequency
difference and McDonald–Kreitman ratio to five digits, and selection slopes
that agree to within 0.0005
([results/recount_comparison.txt](results/recount_comparison.txt)).

## Not re-run

- The palindrome symmetry score (0.92).
- The page's fourth analysis, of insertions and deletions (54 and 20
  species).
- The page's "imprecise test" in 17 other species, which it says "found no
  clear frequency advantage for better-fitting alleles".
- The page's rule for which species to keep (an outgroup distance limit
  "chosen post hoc", which "excluded two species with positive slopes"). The
  page's eight species were used as given.
- The 56 further species, and the "1,510 most strongly periodic" other
  genomes.
- The page's mutation-only simulation (0.27–0.49). Finding 7 is this re-run's
  own control and is not the same simulation.
- How the page chose its 17 species from 20. The page's list was used as given.

## Limitations

- **The statistics are this re-run's own reading.** The page gives cutoffs
  (z above 8, z above 4, a ratio of 0.25) and a recipe in one sentence each,
  but no formulas. Every count and slope here depends on choices the page
  leaves open; findings 1 and 9 show how much.
- **Same public genomes, not new data.** The scan set is read as the 9,123
  species representatives of the two orders in GTDB release 232 (the page says
  9,112 genomes; 3 of the 9,123 have no sequence file listed at NCBI). This is a
  re-analysis with independent code.
- **A positive slope in findings 5–9 does not show selection.** The page
  says so too: a pattern that is decaying gives the same slope. Finding 7
  shows that new mutations that ignore the pattern, in a genome that has it,
  are enough to give a slope this large. The out-of-phase control rules out a
  slope with no pattern behind it, not this.
- **The outgroup tests (findings 10–14) do not show selection for the pattern
  either.** Pooled, they speak against decay alone; species by species only
  in three of the eight (finding 14). The page's own caveat stands: "The trends could
  reflect codon context or a recently lost mutational bias rather than
  selection for periodicity". Neither was tested here. Gene conversion, which
  the page's title names beside selection, is not told apart from selection
  by any test here; only its usual bias toward G and C letters was checked
  (finding 10).
- **The old letter is a guess.** The outgroups are close relatives (3.4% to
  10.3% of lined-up letters differ). Close species can share old variants or
  exchange DNA, and then the letter the outgroups carry need not be the old
  one. Finding 14 tests two forms of this and not others.
- **Fewer than half of the fourfold SNPs are used** (174,749 of 393,941). At
  the rest the two outgroups are not both lined up, do not match the rest of
  the codon, disagree, or carry a third letter. The outgroups line up with
  34% to 87% of the reference genome.
- **The eight species are not independent.** Six are *Prevotella*, and *P.
  melaninogenica*, *P. melaninogenica_B* and *P. jejuni* draw their outgroups
  from the same small group of close relatives. Pooling treats the eight as
  independent, so the pooled intervals are too narrow.
- **The selection-slope model is this re-run's own.** The page gives one
  sentence ("projected to ten genomes, divided into five bins of fit and
  bootstrapped 20 times", with "a constant population size"). Here the slope
  is fitted over all SNPs at once, and the shape of the frequency spectrum is
  left free, so the two slopes need not be on the same scale.
- **The made-up SNPs of findings 12–14** are independent of each other and
  follow a textbook frequency spectrum; real SNPs do neither. The three
  cases with wrong old letters were drawn three times per species and the
  other two once, so a single made-up value can be off by chance.
- **The scale of the slope is unresolved** (findings 6 and 7).
- **The 17 species are not independent.** 13 are *Prevotella*; the page says
  the same of its own sample ("mostly non-independent Prevotella"). Pooling
  treats them as independent, so the pooled intervals are too narrow.
- **Intervals are too narrow for a second reason.** The resampling keeps the
  fitted pattern and its period fixed.
- **A 21-bp period is also seven codons.** Protein features that repeat every
  seven amino acids could add to the signal near 21.0 bp. The intergenic
  slopes (finding 5) speak against genes being the whole story, but the scan
  itself does not separate the two.
- **The z score grows with genome size**, so small or fragmented genomes are
  less likely to pass, and counts by genus partly reflect assembly quality.
- **Alignment.** The page used minimap2. Here genomes are lined up by a
  simple method of this re-run's own: shared 21-letter words that occur once,
  with the letters between two neighbouring matches accepted only when the
  spacing is unchanged and fewer than 30% of them differ. Regions with
  insertions or deletions are left uncalled. Copies of repeated genes can
  still be confused; the "no other variable position within 10 bp" variant
  reduces this.
- **Major is not old.** Findings 5–9 use no outgroups, so the older letter
  is not known for their SNPs.
- **The second count covers the main settings only**, the slopes of two of
  the 21 species, and the outgroup tests of two of the eight. It does not
  cover the per-species intervals (the block resampling), the method variants
  of findings 9 and 10, the usable-pattern rule, the choice of outgroups, or
  the known-answer controls; those rest on the unit tests and on one program.
  Its pooling starts from the first program's per-species slopes.
- **The 0.45 threshold was the page's, set for the page's statistic.**
  Applying it to another statistic is indicative only.
- **Comparison genomes** are random draws, not the page's "most strongly
  periodic others". None passing among 1,000 still allows a true rate of
  about 0.3%.
- **The known-answer control** makes each SNP independent and uses a textbook
  frequency spectrum; its new letters are the commoner kind of change (A↔G,
  C↔T) two times in three. Real SNPs differ on all three counts.
- **A wrong-period check was not conclusive.** Asking the same questions of a
  17-bp or 26-bp pattern mostly finds no usable pattern (in 15 and 9 of the
  17 species). In the 8 species with a usable 26-bp pattern the pooled slope
  is 0.20 (−0.03 to 0.42) on the page's wording and 0.44 (0.08–0.81)
  frequency-weighted. That may be an echo of the real pattern or a sign that
  the test responds to patterns in general; this re-run cannot tell which.
- Two of the 913 listed species genomes have no sequence file listed at NCBI.

## Reproduce

Python 3.12 with numpy and scipy; pyrodigal for the gene predictions. About
11 GB of downloads, and several hours on 8 processor cores.

```
pip install -r requirements.txt
python -I scripts/test_cc237.py
```

GTDB release 232 species table (check it against GTDB's `MD5SUM.txt`):

```
curl --create-dirs -o data/gtdb/sp_clusters_r232.tsv https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/sp_clusters_r232.tsv
python -I scripts/build_listing.py data/gtdb/sp_clusters_r232.tsv data/_listing/page_named_genomes.tsv data/_listing
```

Genomes, each file checked against NCBI's md5:

```
python -I scripts/fetch_genomes.py data/_listing/page_named_genomes.tsv data data/_listing/fetch_log_named.tsv
python -I scripts/fetch_genomes.py data/_listing/species_sets.tsv data data/_listing/fetch_log_species.tsv
python -I scripts/fetch_genomes.py data/_listing/outside_set.tsv data data/_listing/fetch_log_outside.tsv
python -I scripts/fetch_genomes.py data/_listing/scan_set.tsv data data/_listing/fetch_log_scan.tsv
```

The scan (findings 1–4):

```
python -I scripts/scan.py data/_listing/scan_set.tsv data data/scan 8
python -I scripts/scan.py data/_listing/outside_set.tsv data data/outside 8
python -I scripts/scan.py data/_listing/page_named_genomes.tsv data data/named 8
python -I scripts/scan_stats.py results data/_listing data/scan data/outside data/named
python -I scripts/null_sim.py data/_listing/scan_set.tsv data results 500 8
python -I scripts/coherence.py data/_listing/page_named_genomes.tsv data results
```

The SNP test (findings 5–9):

```
python -I scripts/align_species.py data/_listing/species_sets.tsv data data/aln 6
python -I scripts/fit_species.py data/_listing/species_sets.tsv data/aln results 6
python -I scripts/pool_slopes.py results
python -I scripts/decay_sim.py data/_listing/species_sets.tsv data/aln results 6
```

The outgroup tests (findings 10–14):

```
python -I scripts/align_outgroups.py data/_listing/page_named_genomes.tsv data data/aln_out results 8
python -I scripts/fit_outgroup.py data/_listing/species_sets.tsv data/aln data/aln_out results 8
python -I scripts/outgroup_sim.py data/_listing/species_sets.tsv data/aln data/aln_out results 8
python -I scripts/outgroup_sim.py data/_listing/species_sets.tsv data/aln data/aln_out results 8 draw=1 scenarios=decay_outgroups_changed,decay_outgroups_noisy,decay_snps_shared
python -I scripts/outgroup_sim.py data/_listing/species_sets.tsv data/aln data/aln_out results 8 draw=2 scenarios=decay_outgroups_changed,decay_outgroups_noisy,decay_snps_shared
python -I scripts/pool_outgroup.py results
```

The second count (finding 15) and the summary of the numbers quoted above:

```
python -I scripts/recount_independent.py selftest
python -I scripts/recount_independent.py scan data/_listing/recount_scan_sample.tsv data data/recount/scan.tsv
python -I scripts/recount_independent.py species data/_listing/species_sets.tsv data "Prevotella disiens" data/recount/Prevotella_disiens
python -I scripts/recount_independent.py species data/_listing/species_sets.tsv data "Prevotella phocaeensis" data/recount/Prevotella_phocaeensis
python -I scripts/recount_independent.py extra data/_listing/species_sets.tsv data "Prevotella disiens" data/recount/Prevotella_disiens
python -I scripts/recount_independent.py extra data/_listing/species_sets.tsv data "Prevotella phocaeensis" data/recount/Prevotella_phocaeensis
python -I scripts/recount_independent.py pool results/species_slopes.tsv data/recount/pool.tsv
python -I scripts/recount_independent.py species data/_listing/species_sets.tsv data "Alloprevotella tannerae" data/recount/Alloprevotella_tannerae
python -I scripts/recount_independent.py species data/_listing/species_sets.tsv data "UBA6398 sp963660485" data/recount/UBA6398_sp963660485
python -I scripts/recount_independent.py outgroup data/_listing/species_sets.tsv data "Alloprevotella tannerae" data/recount/Alloprevotella_tannerae GCF_015259125.1 GCA_015259305.1
python -I scripts/recount_independent.py outgroup data/_listing/species_sets.tsv data "UBA6398 sp963660485" data/recount/UBA6398_sp963660485 GCA_963626585.1 GCA_963644855.1
python -I scripts/compare_recount.py data data/aln data/recount data/_listing/species_sets.tsv results > results/recount_comparison.txt
python -I scripts/summary.py results
python -I scripts/check_readme.py
```

`-I` runs Python in isolated mode, so that nothing in the download folder can
be picked up as code.

## Files

- `data/_listing/page_named_genomes.tsv` — the 34 genomes the page names,
  with their GTDB species (made by hand from the page and GTDB).
- `data/_listing/scan_set.tsv`, `outside_set.tsv`, `species_sets.tsv` — the
  genome lists, written by `build_listing.py` with a fixed seed.
- `data/_listing/recount_scan_sample.tsv` — the 74 genomes of the second
  count: the 34 named ones and 40 drawn once at random.
- `data/_listing/fetch_log_*.tsv` — every genome downloaded, with the md5 of
  its sequence file.
- `scripts/periodicity.py`, `scan.py`, `scan_stats.py` — the scan.
- `scripts/null_sim.py`, `synth.py`, `coherence.py` — random sequences with
  no periodicity, made-up sequences for the tests, and the half-distance.
- `scripts/align.py`, `align_species.py` — lining up the genomes of a species.
- `scripts/popfit.py`, `fit_species.py`, `pool_slopes.py` — SNPs, fit, slopes
  and pooling.
- `scripts/decay_sim.py` — the known-answer control of finding 7.
- `scripts/align_outgroups.py`, `outgroup.py`, `fit_outgroup.py`,
  `pool_outgroup.py` — choosing and lining up the outgroups, the three
  outgroup tests, and their pooling.
- `scripts/outgroup_sim.py` — the known-answer control of findings 12–14.
- `scripts/recount_independent.py`, `recount_spec.md`, `compare_recount.py` —
  the second count, the specification it was written from, and the comparison.
- `scripts/test_cc237.py` — 41 unit tests on hand-made inputs, including
  sequences with a planted period, sequences with none, a single repeat array
  that must fail the two-halves check, made-up populations with known
  slopes, made-up SNPs with a known selection slope (0 and 1, with and
  without wrong old letters), and the properties of both known-answer
  controls' made-up SNPs.
- `scripts/summary.py`, `check_readme.py` — collect the numbers quoted here,
  and check this README's key numbers against the raw tables with separate
  pooling code.
- `results/summary.txt` — the numbers quoted in this README, collected from
  the tables below.
- `results/genome_stats.tsv` — one row per scanned genome.
- `results/scan_summary.tsv`, `threshold_curve.tsv`, `genus_counts.tsv`,
  `period_hist.tsv` — counts by reading, variant, cutoff, genus and period.
- `results/null_sim.tsv`, `null_sim_summary.tsv`, `coherence.tsv`,
  `coherence_curve.tsv` — the random sequences and the half-distances.
- `results/species_slopes.tsv`, `species_info.tsv`, `species_gate.tsv`,
  `pooled_slopes.tsv`, `criterion.tsv` — the SNP test.
- `results/decay_sim_slopes.tsv`, `decay_sim_summary.tsv` — the known-answer
  control of finding 7.
- `results/outgroup_choice.tsv` — every candidate outgroup and how much of
  the reference it lines up with.
- `results/outgroup_tests.tsv`, `outgroup_info.tsv`, `outgroup_pooled.tsv`,
  `outgroup_criteria.tsv` — the outgroup tests, per species and pooled, and
  the page's thresholds.
- `results/outgroup_sim.tsv`, `outgroup_sim_info.tsv`,
  `outgroup_sim_section2.tsv` — the known-answer control of findings 12–14.
- `results/outgroup_sim_draw1.tsv`, `outgroup_sim_draw2.tsv` and their
  `_info` tables — two more random draws of three of its cases.
- `results/recount_comparison.txt` — the two counts side by side.

## Method notes

**Scan.** For each genome, the chance that two letters *d* positions apart are
the same, minus the chance expected from the genome's letter frequencies, is
counted for every *d* up to 1,300 over all contigs of at least 5,000 bp. The
3-bp rhythm of genes is removed by averaging each three neighbouring
distances, and the slow trend by subtracting a running mean of 43 distances.
The size of the wave at a given period is read with a tapered Fourier sum over
a window of distances (60–250 or 300–1,100 bp, the page's two windows). The
two-turn period is the best period between 20.5 and 22.5 bp. For the SNP
test, when that peak is not clear (z below 8) the period is taken as twice
the best one-turn period; this applies to one of the 17 species and to all
four "nonperiodic" ones. The z score
compares it with the same measurement at periods of 5–40 bp, leaving out the
neighbourhood of the peak and of its harmonics. Variants (other detrending,
no codon averaging, a narrower band, single letters and letter classes) are
in `results/scan_summary.tsv`.

**SNPs.** Each genome of a species is lined up against the species' reference
(see Limitations). A SNP is a reference position with exactly two letters
among the lined-up genomes, lined up in at least half of them, with the rarer
letter in at least two genomes and no tie. The reference counts as one genome.
Genes are predicted with pyrodigal.

**Fit.** From positions where no genome differs, the program counts how often
each letter is followed by each other letter at each distance, and fits two
waves to those counts over distances of 25–150 bp: the two-turn wave and the
one-turn wave at half its period. A letter's raw score at a site is the sum of
the fitted waves over the
unvaried flanking positions 7 to 150 bp away on both sides (the page omits
"the nearest 6 bp"). The raw score is calibrated on unvaried sites of the same
kind, so that there the letter present follows fit with slope 1.

**Slope.** A logistic regression of "this allele is the major one" on the
difference in fit between the two alleles, with one intercept per kind of SNP
(plain), or also with the letters before and after the site and, inside
genes, the gene's letter composition (adjusted). In the frequency-weighted form each SNP's fit
difference is first multiplied by (major count − minor count) / (major count +
minor count). Species are pooled by random effects, as on the page.

**Usable pattern.** A species enters a pooled slope only if the pattern,
fitted on the even-numbered 50-kb blocks of its genome, predicts the letters
of the odd-numbered blocks with z of at least 5.

**Outgroups.** Every outgroup genome the page lists that belongs to the same
genus and to another GTDB species is lined up against the species' reference
in the same way as the species' own genomes. The two that line up with the
largest share of the reference are used. The page does not say which pair
went with which species, except for *P. intermedia*.

**New and old letters.** The SNPs are fourfold sites with exactly two
letters, the rarer one in at least two genomes. A SNP gets a new letter only
if both outgroups are lined up there, carry the reference's letters at the
other two positions of the codon, agree with each other, and carry one of the
SNP's two letters. That letter is taken as old and the other as new. A fixed
difference is a position where the species does not vary and both outgroups
agree on another letter.

**Change in fit.** The calibrated fit of the new letter minus that of the old
one, as in "Fit" above.

**Frequency difference.** Every SNP is brought to a common sample of ten
genomes (the page's "projected to ten genomes"). Among the half of SNPs with
the largest change in fit, the mean frequency of new letters that improve the
fit, minus that of new letters that worsen it.

**Selection slope.** A new letter under selection is expected at higher
frequencies than one that is not, by a known formula (Sawyer and Hartl's, for
a constant population). The program fits one number, the slope, such that
each SNP's selection strength is the slope times its change in fit. The
frequency spectrum of SNPs that change fit by nothing is left free (eight
numbers), so that population history and the SNP filters do not have to
follow a formula. Allowance for wrong old letters: for each pair of letters,
the share of positions that do not vary at which both outgroups show the
other letter is taken as the chance that a SNP is read the wrong way round.
This treats every fixed difference as a change in the outgroups, which is the
worst case (finding 12).

**McDonald–Kreitman ratio.** Improving against worsening changes among fixed
differences, divided by the same among SNPs.

**Intervals** for all three are from resampling 50-kb blocks of the genome
1,000 times, as for the slopes above.

The analyses were scripted with AI assistance (Claude Code).

Author: Daniel Veljjanoski.
