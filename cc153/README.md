# Independent re-run of Claude Conjecture #153

An independent computational check of one entry in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog:

> [#153](https://conjectures.claude.com/genome-gazing/153) — Hypermutation of
> untranscribed DNA may have depleted TA dinucleotides across two-fifths of a
> diatom genome

This repository is not affiliated with Anthropic. It re-runs only the first
evidence section of the page (the TA-depletion scan) and adds one observation.
I am a software engineer, not a biologist: the counts are reproducible, the
interpretation is for people who know the biology.

## Findings

**1. The headline reproduces.** A 2-kb window is "scarred" when its observed TA
count is below 15% of the count expected from its base composition.

| Quantity | Page | This re-run |
|---|---|---|
| *Psammoneis japonica* (GCA_008632985.1) | 36% | 35.6% (15,929 of 44,718 windows) |
| *Asterionellopsis* sp. RCC1712 (GCA_977969985.1) | 13–17% | 14.1% |
| *Gomphonema* sp. RCC431 (GCA_988277055.1) | "also shows the scar" | 13.3% |
| Other diatom assemblies | at most 0.4% in 98 | at most 0.43% in 190 |

The page does not list its 98 control assemblies. This re-run uses every
GenBank assembly under Bacillariophyta (NCBI taxid 2836) as listed on
2026-12-22: 193 assemblies, chosen before looking at any result.

**2. The scar is also CG-depleted.** Observed/expected CG inside and outside
the scar:

| Genome | CG in scar | CG outside | In scar ÷ outside |
|---|---|---|---|
| *P. japonica* | 0.38 | 0.89 | 0.43 |
| *Asterionellopsis* sp. RCC1712 | 0.29 | 0.81 | 0.36 |
| *Gomphonema* sp. RCC431 | 0.36 | 0.78 | 0.46 |

Within each of the three genomes CG falls step by step as TA falls
(`results/cg_bins.tsv`; per-window Spearman ρ 0.81, 0.63 and 0.70).

How this compares with unscarred diatoms:

- **The same tendency exists there, more weakly.** 25 unscarred assemblies have
  at least 20 windows under the TA cutoff. In those windows CG is a median of
  0.85 times the level in the rest of the genome; it is below 0.8 times in 12
  of the 25 and below 0.5 times in 4. So TA-poor DNA tends to be CG-poor in
  diatoms generally. In the scarred genomes the effect is stronger than in most
  (0.36–0.46 times) and covers 13–36% of the windows instead of under 0.5%.
- **A weaker control shows nothing**, but is not like-for-like: the 5% most
  TA-poor windows of each of 188 unscarred assemblies have normal CG (median
  0.99 times the rest). Those windows have a TA ratio around 0.45, far from the
  scar's 0.15.

Can TA loss alone lower CG? TA→TG/CA adds G and C bases but cannot create a CG
pair, so CG observed/expected must fall somewhat by arithmetic. A simulation
that applies TA loss at the scar's rate to each genome's unscarred windows
closes 18–29% of the gap. This assumes the scar started with the same CG level
as the rest of the genome, which cannot be tested here.

What may follow: lost CG also becomes TG and CA, so the TG/CA excess in the scar
is not a clean measure of TA loss. The page's own limitations note that second
alleles "were equally frequent at CG and TA sites".

Background from the literature, not shown by these tables: CG→TG/CA decay of
methylated cytosine is the standard explanation for CG-poor DNA
([review](https://pmc.ncbi.nlm.nih.gov/articles/PMC3205962)), and diatom
transposons are CG-methylated
([Veluchamy et al. 2013](https://www.nature.com/articles/ncomms3091),
[Hoguin et al. 2023](https://link.springer.com/article/10.1038/s42003-023-04629-0)).
If that applies here, the CG depletion fits the page's reading that the scar
lies in silenced, untranscribed DNA.

## Limitations

- Composition counts cannot tell "one process affects both TA and CG" from
  "the scar lies in methylated DNA where CG decays anyway".
- The TA–CG link is not unique to the scarred genomes (see above). It is
  stronger and far more widespread in them.
- Repeat content is not controlled: transposons may be CG-poor by origin.
- Low genome-wide CG is common in diatoms: about 30 of the 188 unscarred
  assemblies are as low as the scarred ones.
- No confidence intervals or significance tests. Neighbouring windows are not
  independent, so window counts overstate the amount of evidence.
- The CG pattern was noticed in *P. japonica* first and then checked in the
  other two scarred genomes. Only three scarred genomes exist.
- Ratios are pooled over groups of windows and not broken down by scaffold, so
  the pattern could be concentrated in particular contigs.
- The per-window correlations are not comparable between scarred and unscarred
  genomes, because unscarred genomes have a much narrower range of TA ratios.
- Not tested: the page's repeat-copy comparison, read-based checks,
  transposon-end analysis and transcription analysis.
- No full literature search was done.

## Reproduce

Tested with Python 3.12 and numpy 2.5 on a 12-core, 32 GB Windows desktop.
Needs about 6 GB of disk. The scans take about 20 minutes, plus the download.
`run_controls.py` and `cg_check.py` load five genomes at a time; lower
`WORKERS` in those files on a machine with less memory.

Run every command from this folder (`cc153/`).

```bash
pip install -r requirements.txt

# 1. Download the assemblies named in the committed listing (about 5 GB,
#    md5-verified, resumable). This rewrites data/_listing/fetch_log.tsv.
python scripts/fetch_diatoms.py data/_listing/diatoms_report.json data

# 2. Unit tests on hand-made sequences.
python scripts/test_ta_scan.py

# 3. Focal genome: headline number and sensitivity grid.
python scripts/ta_scan.py data/GCA_008632985.1/GCA_008632985.1_ASM863298v1_genomic.fna.gz results

# 4. Same scan on all assemblies.
python scripts/run_controls.py data/_listing/diatoms_report.json data results/controls.tsv

# 5. CG check, its unscarred-genome summary, and the TA-loss-only simulation.
python scripts/cg_check.py data/_listing/diatoms_report.json data results
python scripts/cg_unscarred_summary.py results > results/cg_unscarred_summary.txt
python scripts/cg_null_sim.py data GCA_008632985.1 GCA_977969985.1 GCA_988277055.1 > results/cg_null_sim.tsv

# 6. Independent re-count (plain Python, shares no code with the above).
python scripts/recount_independent.py data results GCA_008632985.1 GCA_977969985.1 GCA_988277055.1 > results/recount_independent.txt
```

The committed listing has 195 entries: 193 GenBank (GCA) assemblies, which are
the ones used, and 2 RefSeq (GCF) copies of assemblies already in that set. To
use today's listing instead, replace it first; the counts above will then
differ as NCBI adds assemblies:

```bash
curl "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/2836/dataset_report?page_size=1000" -o data/_listing/diatoms_report.json
```

## Files

| File | Contents |
|---|---|
| `scripts/ta_scan.py` | Window scan for one genome; documents every choice the page leaves open |
| `scripts/run_controls.py` | The same scan over all downloaded assemblies |
| `scripts/cg_check.py` | CG inside vs outside the scar, for every assembly |
| `scripts/cg_unscarred_summary.py` | The two unscarred-genome controls, from `cg_check.tsv` |
| `scripts/cg_null_sim.py` | Simulation: how much CG drop does TA loss alone cause? |
| `scripts/recount_independent.py` | From-scratch re-count used to verify the numpy counting |
| `results/summary.tsv` | *P. japonica*: % scarred for every window size, cutoff and variant |
| `results/windows_2000bp.tsv` | *P. japonica*: per-window counts and ratios |
| `results/dinucleotides.tsv` | *P. japonica*: all 16 dinucleotides, scarred vs unscarred windows |
| `results/controls.tsv` | % scarred for all 193 assemblies, with variants (see below) |
| `results/cg_check.tsv`, `results/cg_bins.tsv` | CG results per genome and per TA level |
| `results/cg_unscarred_summary.txt` | Summary of the two unscarred-genome controls |
| `results/cg_null_sim.tsv` | Simulation output |
| `results/recount_independent.txt` | Output of the independent re-count (all match) |
| `data/_listing/` | The NCBI listing and download log that define the 193 assemblies |

## Method notes

- Non-overlapping windows; a trailing piece shorter than one window is dropped.
- Soft-masked (lowercase) bases count as normal bases.
- A pair counts only when both bases are unambiguous and inside the window.
- Expected count of pair XY = freq(X) × freq(Y) × number of pairs, with
  frequencies from the window itself. The whole-genome alternative is reported
  alongside in `summary.tsv` and `controls.tsv` (`*_global` columns).
- Eligible windows have at least 95% unambiguous bases. The page states this
  filter, and a distinct-10-mer filter, for 1-kb windows only; both are
  reported on and off (`*_nonrepeat` columns).
- `controls.tsv` also has `*_first100Mb` columns, after the page's "first 100 Mb
  of each" wording for its wider eukaryote survey.
- The CG analyses use 44,717 eligible windows in *P. japonica*, one fewer than
  the TA scan, because one window has no defined CG ratio.
- The simulation mutates TA to TG or CA, half each, at a uniform rate. It ends
  with TA slightly above the real scar's level (0.06–0.11 against 0.05–0.10).
- The independent re-count covers the 2-kb base, TA and CG counts: the pooled
  scar and non-scar figures for the three scarred genomes, and every one of the
  45,416 windows of *P. japonica*. It checks the implementation, not the method
  choices, and does not cover other window sizes, the 10-mer filter, the 190
  control assemblies or the simulation.

## Data and credit

Genome assemblies are from NCBI GenBank. The *P. japonica* assembly is from
Roberts et al. 2025 (*Journal of Phycology*). The conjecture, its evidence and
its method description are from Anthropic's Claude Conjectures catalog.

The analysis was scripted with AI assistance (Claude Code).
