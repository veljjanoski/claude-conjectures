# Independent re-run of Claude Conjecture #266

An independent computational check of one entry in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog:

> [#266](https://conjectures.claude.com/genome-gazing/266) — Spacing between
> divergently transcribed bacterial genes may evolve preferentially by whole
> turns of the DNA helix

This repository is not affiliated with Anthropic. It re-runs the page's main
count (length changes of the DNA between neighbouring genes, compared between
sister species) with code written from the page's description, not from the
page's program. I am a software engineer, not a biologist: the counts are
reproducible, the interpretation is for people who know the biology.

## Terms

- **Spacer**: the DNA between two neighbouring genes. **Divergent**: the two
  genes point away from each other. **Convergent**: they point toward each
  other. **Tandem**: they point the same way.
- **Sister species**: two species that are each other's closest relative in
  the GTDB release 226 tree.
- **Length change**: the difference in length of the same spacer in the two
  sister species, read from gene coordinates.
- **Whole-turn preference**: how much more common changes of 11.2, 22.4, ... bp
  (whole turns of the DNA helix) are than changes half-way between. It is
  half the log of that ratio: 0 means no preference; 0.35 means about twice
  as common.
- **Excess**: the preference of divergent spacers minus that of convergent
  spacers (the page's control).

## Findings

**1. The pattern is there again, and the page's three criteria are met.**
This re-run uses 10,717 sister pairs in 2,907 genera. The page used 4,763
pairs from the same GTDB release, so this is a re-analysis with independent
code and a wider pair set, not a test on new genomes.

| Quantity | Page | This re-run |
|---|---|---|
| Length changes of 4–70 bp, divergent | 273,491 | 1,027,916 |
| Length changes of 4–70 bp, tandem | 950,890 | 2,879,086 |
| Length changes of 4–70 bp, convergent | 249,458 | 806,644 |
| Whole-turn preference, divergent | 0.14 (0.13–0.15) | 0.13 (0.11–0.15) |
| Whole-turn preference, tandem | 0.062 | 0.069 (0.056–0.081) |
| Whole-turn preference, convergent | "near zero" | 0.008 (0.003–0.015) |
| One-turn changes (11–12 bp) against the smooth background | 122% | 132% |
| 1.5-turn changes (17 bp) against the smooth background | 82% | 81% |
| Best-fitting period, divergent | 11.0–11.4 bp | 11.4 bp (11.3–11.5) |
| Excess, divergent over convergent | 0.19 (0.18–0.21), 0.20 and 0.20 in three other genome sets¹; 0.18 in 10,439 further sister pairs | 0.13 (0.11–0.15) |
| Excess beyond the one-turn peak | 0.11¹ | 0.067 (0.048–0.086) |
| Best-fitting period of the excess | 11.3 bp¹ | 11.3 bp (11.2–11.4) |
| Well-sampled groups with a positive excess | 86% of 93 species clusters¹ | 85% of 584 genera |

¹ Page figures for "older" changes in its NCBI genome sets, not for the
sister-species set of the rows above them. The page set its criteria for that
analysis.

Intervals in the right-hand column are 95% bootstrap intervals from resampling
whole genera. "Beyond the one-turn peak" is read here as changes of 15–60 bp.

The page's three criteria, applied to this re-run:

| Criterion from the page | This re-run | Met |
|---|---|---|
| Period of the excess within 10.8–11.6 bp | 11.3 bp | yes |
| Lower 95% bound of the excess above 0.03 | 0.110 | yes |
| Lower 95% bound above zero beyond the one-turn peak | 0.048 | yes |

The excess here (0.13) is smaller than the page's 0.18–0.20. Three of those
page figures are for "older" changes in other genome sets. The fourth, 0.18,
is from sister pairs of a later GTDB release, matched by their two flanking
genes much as here; this re-run does not explain that gap. For its own
release-226 sister set the page gives no excess, only the two preferences
(0.14 divergent, near zero convergent), and those agree with this re-run.

**2. The wave sits in the 60% of divergent changes whose gene starts line up
between the two species. The other 40% show steps of 3 bp and almost no wave.**

![Frequency of each length change relative to a smooth background](results/relative_frequency.svg)

"3-bp steps" below is how much more frequent a multiple of 3 bp is than the
two sizes next to it, on average.

- In all divergent changes (top panel) the 3-bp steps are 31%. They are 17%
  in tandem spacers and 3% in convergent spacers.
- A gene start called at a different codon moves a spacer boundary by a
  multiple of 3 bp. A divergent spacer is bounded by two gene starts, a tandem
  spacer by one and a convergent spacer by none.
- Splitting the divergent changes by whether the start of each flanking
  protein lines up between the two species:

| Divergent changes | Share | Whole-turn preference | Excess over convergent | 3-bp steps |
|---|---|---|---|---|
| Both starts line up (middle panel) | 60% | 0.22 (0.20–0.24) | 0.20 (0.18–0.23) | 3% |
| At least one does not | 40% | 0.014 (0.005–0.023) | 0.031 (0.021–0.041) | 65% |

  (Each row's control is the convergent changes sorted by the same test,
  applied there to the ends of the two proteins.)

- Where both starts line up, a smooth wave remains, with peaks at 12, 23, 34,
  45, 57 and 67 bp. The page reports peaks "near 23, 33, and 45 bp".
- So the 0.13 of finding 1 is a mixture of a larger value in one part and
  about zero in the other. I cannot tell whether the other 40% are annotation
  differences (a shifted start adds a multiple of 3 bp to any real change and
  would blur a wave) or real changes to where the proteins start.
- The test looks at protein sequence only, never at spacer length. It does
  lean toward better-conserved proteins, and a stricter protein match alone
  raises the excess to 0.16.
- The page's headline compares 11–12 bp with 17 bp, and 12 is a multiple of 3.
  Size by size the contrast holds without that help. All divergent changes:
  11 bp 123%, 12 bp 141%, 17 bp 81%, 18 bp 104%. Where both starts line up:
  11 bp 142%, 12 bp 144%, 17 bp 84%, 18 bp 88%.

**3. The ranking of groups is the same. Actinomycetota and Pseudomonadota are
smaller than on the page.** Excess of divergent over convergent spacers:

| Group | Page | This re-run |
|---|---|---|
| Actinomycetota | 0.34 | 0.17 (0.14–0.19) |
| Actinomycetota without *Streptomyces* | 0.22–0.28 | 0.15 (0.13–0.16) |
| Pseudomonadota | 0.18 | 0.12 (0.10–0.13) |
| Bacillota | 0.05, interval includes zero; 0.09–0.14 in three further analyses | 0.060 (0.044–0.076) |
| Archaea | "only a weak whole-turn preference" | 0.04 (0.01–0.07); beyond the one-turn peak 0.02 (−0.03 to 0.05) |
| *Streptomyces* | 0.22² | 0.21 (0.20–0.22, pairs resampled) |
| Everything except *Streptomyces* | 0.09² | 0.12 (0.11–0.13); 0.10 (0.09–0.11) with large genera weighted down |
| All, large groups weighted down | 0.11² | 0.10 (0.09–0.11) |

² From the page's analysis balanced by taxonomic class. "Weighted down" here
means no genus counts for more than 1,000 changes, which is not the same
balancing.

The page's phylum figures are from an exploratory analysis of a different
genome set, so the two columns are not like for like.

The preference also falls with distance between the two species, as the page's
limitations say. From the closest quarter of pairs to the most distant, the
divergent preference is 0.18, 0.16, 0.12 and 0.07.

**4. How far the numbers move with method choices.** All on the full set
(`results/fits.tsv`).

| Choice | Excess | Excess beyond the one-turn peak | Best period (bp) |
|---|---|---|---|
| As in the first table (quadratic background) | 0.1297 | 0.0666 | 11.3 |
| Cubic background | 0.1193 | 0.0684 | 11.2 |
| 4th-degree background | 0.0999 | 0.0692 | 11.3 |
| 5th-degree background | 0.0922 | 0.0656 | 11.3 |
| Sizes that are multiples of 3 bp left out | 0.1428 | 0.0770 | 11.3 |
| Wave free to peak anywhere, not forced onto whole turns | 0.1293 | 0.0669 | 11.2 |
| Only spacers with two more matched genes on each side | 0.1525 | 0.0835 | 11.3 |
| Shorter spacer copy 30–99 bp | 0.0962 | 0.0314 | 11.2 |
| Shorter spacer copy 100–199 bp | 0.1357 | 0.0742 | 11.3 |
| Shorter spacer copy 200–700 bp | 0.1155 | 0.0584 | 11.4 |
| No length or contig limits | 0.1273 | 0.0681 | 11.3 |

With genera resampled, the lowest 95% bound in any row is 0.075 for the excess
(5th-degree background) and 0.015 beyond the one-turn peak (30–99 bp), and
the best period is 11.2–11.4 bp, so the three criteria are met in every row.

One caution on the first peak. In simulated data with **no** wave at all
(counts drawn from a smooth 5th-degree curve fitted to each spacer type), the
quadratic background still reports a divergent preference of 0.039, one-turn
changes at 110% and an excess of 0.018. So part of the 132% is the background
model, not the wave: with a 5th-degree background the one-turn figure is 124%.
The same simulation gives −0.004 (−0.011 to 0.002) for the excess beyond the
one-turn peak and puts the best period inside 10.8–11.6 bp in 0 of 500 runs.
Those two statistics are the ones the background shape does not produce. Two
caveats: a 5th-degree curve can follow part of a real first peak, so the
simulation is conservative; and its ranges reflect counting noise only, for
this one background shape, so this is not a significance test.

**5. Implementation checks.** A second program, written from a prose
description by a separate AI agent that never saw the main code, re-counted
1,051 pairs: 1,000 drawn at random plus the 60 *Streptomyces* pairs used
during development (8 are in both, and one of the 1,052 has a withdrawn
genome). All 168,897 non-empty cells (pair × spacer type × size) are
identical: 907,914 changes in both. This checks the implementation, not the
method choices. There are 13 unit tests on hand-made genomes and planted waves.

## Limitations

- **Not new data.** The sister species come from GTDB release 226, the release
  the page used for its main set. The page says its 11.2 bp period and the
  convergent control "were exploratory choices informed by these data". This
  re-run tests whether independent code finds the same thing in largely the
  same genomes, not whether the pattern holds in fresh ones.
- **Different pairs and different matching.** The page does not say how its
  19,991 assemblies or its 4,763 pairs were picked, or give its program. Here:
  RefSeq genomes only, pairs that are each other's nearest neighbour after the
  tree is cut down to those genomes, and "same spacer" decided by matching the
  two flanking proteins. Exact agreement with the page is not expected.
- **Gene coordinates only, no DNA sequence.** No alignment, so a length change
  is a net difference and cannot be split into single insertions or deletions.
  The page's control matched for "short repeats, and A/T periodicity" is not
  reproduced; only length is matched (the three length ranges above).
- **No split by age.** The page's main excess uses "older" changes (at least
  three of six flanking proteins differ). That rule is not applied here. In
  0.2–0.4% of changes both flanking proteins are identical; the rest would be
  "older" on a two-protein version of the rule.
- **Gene starts are predictions.** A divergent spacer is bounded by two
  annotated start positions, and a wrong start shifts the length by a multiple
  of 3 bp. Finding 2 and the multiple-of-3 row address this with one
  particular test of start agreement. It cannot rule the problem out, and it
  also removes real changes to where a protein starts. The page's control
  with "coordinates independent of gene starts" is not reproduced.
- **Convergent spacers are shorter** (median 80 bp against 184 bp for
  divergent), so the control is not matched in length except in the three
  length ranges.
- **The first peak depends on the background model** (see finding 4).
- **Many readings were tried.** Eleven filter readings and six fit variants
  were run and all are in `results/fits.tsv`; the ones shown were not picked
  for agreement, but a reader should know the number. The 15–60 bp range for
  "beyond the one-turn peak" is this re-run's choice; starting at 14 or 17 bp
  gives 0.065 and 0.063.
- **Intervals** resample genera. The page resampled "species clusters defined
  by shared proteins", which are not available here. The *Streptomyces*
  interval resamples pairs inside one genus and is too narrow.
- 33 of the 21,496 genomes had no annotation files at NCBI on 2026-12-22, so
  31 of the 10,748 listed pairs are missing.
- Not tested: the page's sections on tRNA genes, indel position within the
  spacer, recent against older changes, transcription start sites and strains.
- I have no training in biology.

## Reproduce

Tested with Python 3.12 and numpy 2.5 on a 12-core, 32 GB Windows desktop.
The full run needs about 26 GB of disk, about 3 hours of download and about
2.5 hours of computing. Steps 5–7 need no download: they start from the
committed `results/pair_counts.npz`.

Run every command from this folder (`cc266/`).

```bash
pip install -r requirements.txt

# 1. Unit tests on hand-made genomes and planted waves.
python -I scripts/test_cc266.py

# 2. Download annotation and protein files for the genomes in the committed
#    pair list (about 25 GB, md5-verified, resumable). This rewrites
#    data/_listing/fetch_log.tsv. For a quick trial use
#    data/_listing/small_set_streptomyces60.tsv instead (120 genomes, 243 MB).
python -I scripts/fetch_pairs.py data/_listing/sister_pairs_r226.tsv data data/_listing/fetch_log.tsv

# 3. Match spacers in every pair (10 worker processes; about 2 h 20 min).
python -I scripts/run_pairs.py data/_listing/sister_pairs_r226.tsv data data/matched 10

# 4. Count length changes per pair, spacer type and size, for every reading.
python -I scripts/collect.py data/_listing/sister_pairs_r226.tsv data/matched results

# 5. Fits, intervals, variants and the no-wave simulation (about 7 minutes).
python -I scripts/turn_stats.py results/pair_counts.npz data/_listing/sister_pairs_r226.tsv results 1000

# 6. The figure.
python -I scripts/plot_svg.py results/relative_frequency.tsv results/relative_frequency.svg

# 7. Independent re-count of the sample pairs and cell-by-cell comparison
#    (needs the downloads of step 2; about 35 minutes).
python -I scripts/recount_independent.py data/_listing/recount_sample.tsv data data/recount_independent.tsv > results/recount_independent.txt
python -I scripts/compare_recount.py results/pair_counts.npz data/_listing/recount_sample.tsv data/recount_independent.tsv > results/recount_compare.txt
```

The pair list is committed. To rebuild it from GTDB (10 MB):

```bash
mkdir -p data/gtdb
for f in bac120_r226.tree.gz ar53_r226.tree.gz bac120_taxonomy_r226.tsv.gz ar53_taxonomy_r226.tsv.gz MD5SUM.txt; do
  curl -o data/gtdb/$f https://data.ace.uq.edu.au/public/gtdb/data/releases/release226/226.0/$f
done
python -I scripts/sister_pairs.py data/gtdb data/_listing/sister_pairs_r226.tsv
```

## Files

| File | Contents |
|---|---|
| `scripts/sister_pairs.py` | Picks sister pairs from the GTDB trees; documents each choice |
| `scripts/fetch_pairs.py` | Downloads and md5-checks the NCBI files |
| `scripts/spacers.py` | Reads annotations, matches proteins, matches spacers |
| `scripts/run_pairs.py` | Runs `spacers.py` over all pairs |
| `scripts/collect.py` | Counts changes under eleven filter readings |
| `scripts/turnfit.py` | The two regressions and the period scan |
| `scripts/turn_stats.py` | Statistics, bootstrap intervals, variants, simulation |
| `scripts/plot_svg.py` | Draws the figure |
| `scripts/recount_independent.py` | From-scratch re-count; shares no code with the above |
| `scripts/compare_recount.py` | Compares the two counts cell by cell |
| `scripts/test_cc266.py` | Unit tests |
| `results/fits.tsv` | Every statistic, for every reading, subset and variant |
| `results/counts.tsv` | Changes per size (1–100 bp) and spacer type, per reading |
| `results/relative_frequency.tsv`, `.svg` | Each size against the smooth background, for two readings |
| `results/period_scan.tsv` | Every period from 9.0 to 14.0 bp |
| `results/genus_excess.tsv` | The excess in each of the 584 well-sampled genera |
| `results/collect_summary.tsv` | Totals, median spacer length, share of multiples of 3 |
| `results/pair_counts.npz` | Counts per pair (input of `turn_stats.py`) |
| `results/recount_independent.txt`, `results/recount_compare.txt` | Output of the independent re-count and of the comparison |
| `data/_listing/sister_pairs_r226.tsv` | The 10,748 pairs: accessions, taxonomy, tree distance |
| `data/_listing/fetch_log.tsv` | Download status and md5 of every file |
| `data/_listing/recount_sample.tsv`, `small_set_streptomyces60.tsv` | The re-count sample and the 60-pair trial set |

## Method notes

- **Pairs.** Species representatives of GTDB release 226 (bacterial and
  archaeal trees) that are RefSeq assemblies, so every genome was annotated by
  NCBI's own pipeline (in whatever version was current at the time). The tree
  is cut down to those. A pair is two leaves
  that are each other's only sibling and share a GTDB genus. 8,585 of the
  10,717 pairs are also siblings in the full tree; restricted to those the
  excess is 0.1365.
- **Genes.** Only intact protein-coding genes flank a counted spacer: not
  pseudo, not partial, one coding row, protein present. Neighbours are
  consecutive genes on a contig, with nested genes skipped.
- **Same spacer.** Proteins are matched between the two genomes as reciprocal
  best hits by shared 5-letter words, ignoring words found in more than 20
  proteins of either genome; ties give no match. A spacer is the same in both
  genomes when its two flanking genes are matched and are again neighbours, in
  the same or the mirrored arrangement.
- **Filters** (the "page filters" reading): both copies 30–700 bp, both
  contigs at least 20 kb, no repeat feature in the spacer, and each flanking
  protein pair sharing at least 20% of the shorter protein's words. The page
  states the first two for its later genome sets, not for the sister-species
  set. Other readings are in `scripts/collect.py`.
- **Starts line up** (finding 2, reading `bound_ok`). For each flanking
  protein, the end that faces the spacer is compared between the two species:
  the two proteins must share a 5-letter word at the same distance from that
  end, within 30 residues. For a divergent spacer both ends are protein
  starts; for a convergent spacer both are protein ends.
- **3-bp steps.** The count at each multiple of 3 bp from 9 to 69, divided by
  the mean count of the two sizes next to it, averaged (`step3_*` in
  `results/fits.tsv`).
- **Preference.** Poisson regression of the count at each size (4–70 bp) on a
  polynomial in log size plus a cosine of period 11.2 bp; the cosine
  coefficient is the preference. The page states the quadratic background for
  its logistic regression only; using it here too is this re-run's reading.
- **Excess.** Logistic regression of spacer type (divergent against
  convergent) on size (7–60 bp) with the same terms, as the page words it.
- **Period.** The period from 9.0 to 14.0 bp (step 0.1) with the highest
  likelihood among those with a positive coefficient.
- **Against the smooth background.** Observed count divided by the polynomial
  part of the fit that also contains the cosine.
- **Well-sampled genus.** At least 150 divergent and 150 convergent changes of
  7–60 bp, after the page's rule for species clusters.
- **Intervals.** 2.5th to 97.5th percentile of 1,000 bootstrap draws for the
  main set, 333 for subsets and variants; seed 266.
- An AI review of the code, done without sight of the results, led to the
  free-phase, multiple-of-3, background-degree, simulation, genus-bootstrap and
  length-range variants reported above.

## Data and credit

Genome annotations and proteins are from NCBI RefSeq. The species tree and
taxonomy are from the [Genome Taxonomy Database](https://gtdb.ecogenomic.org/),
release 226. The conjecture, its evidence and its method description are from
Anthropic's Claude Conjectures catalog.

The analysis was scripted with AI assistance (Claude Code).
