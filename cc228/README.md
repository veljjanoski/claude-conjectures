# Independent re-run of Claude Conjecture #228

An independent computational check of one entry in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog:

> [#228](https://conjectures.claude.com/genome-gazing/228) — A GIY-YIG
> nuclease with a sigma-54-like domain may promote length changes in bacterial
> simple sequence repeats

This repository is not affiliated with Anthropic. It re-runs the page's main
analyses with code written from the page's description, not from the page's
program. My background is software engineering, not biology: the counts are
reproducible, and the biological interpretation is left to specialists.

**In short.** The page's observations reproduce. A short DNA word (TTGC or
TTGA, the "half-site") sits just before 197 of 222 AAG/AAGC repeats near the
gene (89%; the page: 177 of 181), against 17 of 203 such repeats in related
genomes without the gene (8%; the page: 25 of 138). If a half-site that
overlaps the first two letters of the repeat is also counted, the re-run gives
212 of 222 (95%) against 36 of 203 (18%), close to the page's two figures.
Shuffling the DNA before each repeat leaves about 15 of 219 with a half-site.
The pattern is not one family's: it is seen in 77 of the 112 families and 25
of the 35 phyla that have the gene. The exception the page names holds too:
none of the 12 Campylobacterota genomes with the gene has such a repeat near
it.

The page's group tests and its codon tests also reproduce in direction and
rough size. Its test of whether the half-site is only a by-product of the
protein encoded there gives 0.84 against 0.24 after shuffling codons (the
page: 0.83 against 0.33).

The title's claim, that the nuclease *promotes length changes*, is the part
the page itself leaves open, and this re-run cannot close it either. Public
genomes of the same species give few loci to compare (31 near the gene). In
those, repeats at a half-site differ in length between copies with identical
surroundings more often than similar repeats in genomes without the gene (a
mean of 62% of comparisons per locus against 23%; the page: 38% against 18%).
Between copies whose surroundings differ slightly there is no visible excess
(83% against 79%, 3 loci against 8; the page: 44% against 34%). The page's own
pre-set test for "faster change" could not be applied as defined: it needs
copies with one to nine flanking differences, and only 4 loci here have them.

The data overlap with the page's: the same public genome collection (GTDB
release 232), and a gene model built from one of the page's own seed genes.
So this is a re-analysis with independent code, not a replication on new
data.

## Terms

- **Simple sequence repeat**: a short DNA word written many times in a row,
  such as AAGAAGAAGAAG. The word is the *unit*. Such repeats gain or lose
  units easily when DNA is copied.
- **AAG and AAGC repeats**: repeats whose unit is AAG or AAGC, in any
  rotation and on either strand (GAA, AGA, CTT, TTC and so on all count as
  AAG).
- **Half-site**: the four letters TTGC or TTGA just before a repeat, when the
  repeat is read in its AAG direction. It looks like half of the sequence
  that a protein called sigma-54 binds.
- **Gap**: the number of letters between the half-site and the repeat. Gap 0
  means they touch. A negative gap means the half-site's last letters are
  also the repeat's first letters.
- **The gene**: a predicted protein of about 400 amino acids with two parts:
  a DNA-binding part that resembles sigma-54's, and a GIY-YIG nuclease part
  (a nuclease cuts DNA).
- **Profile**: a statistical model of a protein family, used to recognise
  members of it. A protein gets a score in "bits"; higher means a better
  match.
- **GTDB**: the Genome Taxonomy Database. It names one *representative*
  genome for each species.
- **Contig**: one continuous piece of an assembled genome. Many of the
  genomes here are in hundreds of pieces.
- **Control genome**: a genome from the same family or order with no protein
  that matches the gene, not even partly.
- **Partial match**: a protein that matches only one part of the gene, or
  both parts weakly. Genomes with only a partial match are kept apart from
  both the gene genomes and the controls.
- **Shuffled control**: the letters before a repeat are put in random order
  and the count is made again, to see how often a half-site appears by
  chance.
- **Codon**: three DNA letters that stand for one amino acid of a protein.
  Most amino acids have several codons, so the DNA can change without
  changing the protein.

## Findings

**1. The gene is in 205 bacterial species representatives; the page counts
165.** All 199,923 representative genomes of GTDB release 232 were searched
(their predicted proteins, 132 GB, checksum matched). The page's gene model is
not published, so I built one from one of the page's seed genes (see Method
notes). The gene rule was fixed before any repeat was counted on the full set.

| Rule | What it requires | Genomes |
|---|---|---|
| strict | both parts score 100 or more | 109 |
| main | nuclease part 25 or more and DNA-binding part 15 or more | 205 |
| loose | main, or a partial match | 447 |

The 109 strict genomes are mostly Burkholderiales; the other 96 score lower
on both parts and are spread over many phyla. Gene prediction and search were
repeated on the downloaded genomes with my own gene finder, and gave the same
call as the census for all 2,593 genomes. Two archaeal genomes also carry a
strict copy; they are in the census table and not in the counts below, which
are of bacteria as on the page.

**2. The half-site precedes most AAG/AAGC repeats near the gene, and few
elsewhere.** Repeats of 20 letters or more; "near" is within 5 kb of the gene;
controls are 2,146 genomes without the gene from the same families or orders
(the page used 2,057).

| | Page | Re-run |
|---|---|---|
| Near repeats with a half-site | 177 of 181 | 197 of 222 |
| Control repeats with a half-site | 25 of 138 | 17 of 203 |
| Gene genomes with a repeat near the gene | 123 of 165 | 156 of 205 |
| Control genomes with such a repeat anywhere | 107 of 2,057 | 140 of 2,146 |
| Gene copies with 5 kb of sequence on both sides that have a repeat within 5 kb | 57 of 66 | 70 of 90 |
| The same, in Campylobacterota | 0 of 5 | 0 of 11 |

The same count under other choices:

| Reading | Near, with half-site | Control, with half-site |
|---|---|---|
| main (gap 0 to 3) | 197 of 222 | 17 of 203 |
| gap −2 to 3 (half-site may overlap the repeat) | 212 of 222 | 36 of 203 |
| gap 0 to 1 | 193 of 222 | 15 of 203 |
| gap 0 to 8 | 197 of 222 | 22 of 203 |
| TTGC only | 197 of 222 | 14 of 203 |
| strict gene rule | 146 of 157 | 17 of 203 |
| loose gene rule | 231 of 257 | 17 of 203 |
| near = 3 kb | 194 of 219 | 17 of 203 |
| repeats of 15+ letters | 207 of 234 | 28 of 798 |
| repeats of 25+ letters | 117 of 137 | 12 of 134 |

The "gap −2 to 3" row matters. When TT is followed directly by a GAA repeat,
or TTGC by an AAGC repeat, the last two letters of the half-site are also the
first two of the repeat. My main window does not count these; the page's
figures (98% and 18%) are matched closely when they are counted (95% and
18%), so the page probably counted them. Both readings give the same
conclusion.

**3. Chance does not produce it.** The 50 letters before each repeat were
shuffled 200 times, keeping the counts of neighbouring letter pairs.

| Repeats | With half-site | After shuffling (mean; middle 95%) |
|---|---|---|
| near the gene | 197 of 219 | 15.0 (8 to 23) |
| control genomes | 17 of 194 | 9.1 (4 to 14) |

Repeats of all other units, over whole genomes, have a half-site in 2.8% of
cases in control genomes (5,456 of 195,435) and 3.3% in gene genomes (715 of
21,345). The control repeats are a little above chance (17 against 9); 13 of
the 17 lie inside a gene on its coding strand, where the encoded protein can
favour the same letters (finding 7).

**4. The pattern is spread over many groups of bacteria.** Counts by genome
are not independent: related genomes share ancestry. By family, 90 of the 112
families with the gene have a repeat near it, and 77 have one with a
half-site; in the 186 families with control genomes, 12 have a control repeat
with a half-site. By phylum, 25 of the 35 phyla with the gene show a
half-site at a near repeat (the page: 25 of 32). Pseudomonadota give 121 of
125, all other phyla together 76 of 97.

**5. The layout at the locus is regular.** Of the 222 near repeats, 81 are
AAGC repeats and 141 are AAG repeats. Of the AAGC repeats, 73 lie within 500
letters downstream of the gene on its strand, 64 of those outside any gene.
Of the AAG repeats, 131 lie downstream on the gene's strand inside the next
gene or one close by, on that gene's coding strand. Half-site by position:
inside a gene 126 of 149; outside genes 70 of 71.

**6. The page's group tests.** Gene copies are grouped by protein similarity,
and a group counts if enough of its loci have a half-site at a repeat. Only
loci with 3 kb of sequence downstream are scored (147 of 217).

| Test | Page | Re-run | Re-run, shuffled (mean; largest of 200) |
|---|---|---|---|
| Exploratory: groups at 85% identity with a half-site | 231 of 316 (26 shuffled) | 69 of 106 | 11.7; 20 |
| Pre-set strict test: groups at 40% identity, half or more of loci | "enriched", no count | 9 of 19 | 0.47; 3 |
| Strict, half-site with GG eight letters before it | "enriched", no count | 7 of 19 | 0.02; 1 |
| Strict, AAG and AAGC repeats left out | 8 of 60 | 1 of 19 | 0.0; 0 |

The page calls its strict test "inconclusive because too few groups had
half-sites". Here it is clear of its shuffles, on 19 groups. Leaving out the
two repeat types removes the signal, as on the page: the half-site belongs to
AAG and AAGC repeats, not to repeats in general. One group of 13 loci and one
of 10 (Campylobacterota) have almost no sites; one group of 57 has 53.

**7. The half-site is not just a by-product of the protein.** Inside genes
the AAG repeat is read as GAA codons (glutamate), usually after an alanine;
the alanine codon gives the GC of TTGC and the codon before it gives the TT.
So a conserved protein could produce the site with no signal in the DNA. The
page's three tests, on repeats within 3 kb of the gene:

| Test | Page | Re-run |
|---|---|---|
| Repeats inside genes with a half-site, real against codons shuffled | 0.83 against 0.33 | 0.84 against 0.24 (120 repeats) |
| The same, as means over 11 groups | | 0.79 against 0.23 |
| Codon before the alanine ends in TT | 521 of 521 | 93 of 98 |
| Other codons for the same amino acid, in the same genes, ending in TT | 29% | 17% pooled; 26% as a mean per repeat |
| Repeats outside genes with a half-site, real against shuffled | 0.76 against 0.12 (28 groups) | 1.00 against 0.05 (70 repeats, 5 groups) |

Shuffling codons keeps the protein and the gene's codon counts and changes
the DNA. Most of the sites go away. The repeats outside genes,
where no protein is encoded, all have the site. The page notes these tests
were designed after the protein motif had been seen; that applies here too.

**8. Similar genes in genomes without the gene do not have the
combination.** The 117 genes that hold a near repeat with a half-site were
used as queries, and similar genes were sought in every genome (30% identity
over 60% of the query). A region is the similar gene plus 1.5 kb each side.

| Where the similar gene is | Regions | With a repeat and half-site |
|---|---|---|
| control genomes | 48,418 | 11 |
| gene genomes, away from the gene | 4,251 | 23 |
| genomes with a partial match only | 3,985 | 39 |

The page reports 16 of 4,529 regions in genomes without the gene, with a
different definition of the query genes (see Not re-run). The combination
goes with the gene, not with the neighbouring gene family.

**9. The repeat with a half-site also occurs away from a recognised copy.**
The page says the repeats are "mostly near its own gene" and mentions loci
"apparently lacking the gene". Here:

| Where the AAG/AAGC repeat is | With half-site |
|---|---|
| genome with the gene: within 5 kb of a copy | 197 of 222 |
| genome with the gene: same contig, more than 5 kb away | 6 of 6 |
| genome with the gene: on a contig without a copy | 26 of 45 |
| genome with a partial match only: within 5 kb of it | 33 of 34 |
| genome with a partial match only: elsewhere | 19 of 40 |
| genome without the gene | 17 of 203 |

So 84 repeats with a half-site sit in a genome that has the gene, or a piece
of it, but not next to a recognised full copy. Many of these genomes
are in hundreds of pieces, so "on another contig" does not mean far away. The
partial matches next to such a repeat are mostly short or split proteins with
weak scores on both parts (11 of 26) or the nuclease part alone (5 of 17).
Proteins with only the DNA-binding part rarely have one (8 of 216). I cannot
tell a broken gene from a broken assembly.

**10. Length differences: same direction as the page, too few loci to
decide.** Each repeat locus of a representative genome was looked for in
other genomes of the same species (533 genomes; every one GTDB lists for
species with the gene, up to 40 per species). Two copies of a locus make a
pair; its "flank differences" are counted over the 150 letters on each side.

| Comparison | Page | Re-run |
|---|---|---|
| Pairs with 1–9 flank differences whose repeat lengths differ | 88 of 147 | 10 of 15 (5 loci) |
| Identical flanks: mean share of differing comparisons per locus, near the gene against controls | 38% against 18% (32 and 157 loci) | 62% against 23% (31 and 27 loci) |
| 1–3 flank differences (up to 1%): the same | 44% against 34% | 83% against 79% (3 and 8 loci) |
| 18–36 letters, 1–9 flank differences: half-site repeats against other repeats near the gene | 80 of 138 against 9 of 37 pairs; odds ratio 4.1 | 3 of 4 against 2 of 15 loci |

Here "near" is within 10 kb of the gene, "controls" are AAG/AAGC repeats in
species without the gene, and repeats must average 18 letters or more.

With identical flanks, loci at a half-site differ in length in 19 of 31
cases (one pair drawn at random per locus), control loci in 6 of 27, and
other repeats near the gene in 3 of 57. Three cautions:

- Loci of one species are compared in the same pairs of genomes, so they are
  not independent. With one pair per species: 15 of 20 against 4 of 21
  controls.
- The control repeats are shorter (median 19 letters against 25), and longer
  repeats change more easily. For pairs averaging 20 letters or more the
  figures are 18 of 30 against 4 of 18 loci (odds ratio 5.25, 1.39 to
  19.85, P = 0.017; 10 of 19 against 2 of 13 species, P = 0.06).
- The other repeats near the gene are a different kind: mostly units of 5 to
  12 letters written two to four times. The page makes the same point.

The page set a threshold in advance for "faster change": an odds ratio of at
least 3 with P below 0.01, on pairs with one to nine flank differences. On
those pairs this re-run has 4 loci at a half-site, which is too few to test.
With identical flanks included the odds ratio is far above 3, but that is not
the test the page defined, and the first two cautions apply. A difference in
length between two assemblies can also be an assembly artefact, as the page
says.

**11. Known-answer control.** 1,864 repeats were inserted into 233 real
control genomes, half with a half-site 0 to 3 letters before them, on either
strand. All 1,864 were found with the planted length and the planted answer;
no repeat appeared that was not planted, and the repeats already there were
unchanged.

**12. A second program gives the same counts.** It was written from a prose
description (`scripts/recount_spec.md`) by an AI agent that was not shown the
main code. On the full set 1,511 values were compared and 1,506 agree: each
AAG/AAGC repeat (position, unit, strand, half-sites, distances to the gene,
in-gene status), the thirteen readings of finding 2, the splits, the
other-unit background, the codon-before-alanine count, and the pair counts of
finding 10. The 5 that differ are one case. Three control repeats touch the
end of a contig, so some of the 7 letters before them are missing; the
description did not say how to treat that, and the second program calls them
"inside a gene" where mine says "at a gene edge". None of the three has a
half-site and no count in this README depends on it. The second program
guards against coding errors, not against wrong choices of method. It does
not cover the gene search, the shuffles or the group tests.

## Not re-run

- **The GG and the two protein residues** (the page: GG at 92% of loci whose
  protein keeps both residues, 25% of the others; 680 proteins). GG is scored
  only inside the strict group test (finding 6).
- **Whole sigma-54 promoter motifs** in 75,153 and about 149,000 genomes
  without the gene.
- **Genomes without the sigma-54 gene** (the page: 21 of 24 loci still had
  the site).
- **Gene loss** (958 copies of the loci; 364 *Arcobacter butzleri*
  assemblies).
- **The page's own loci.** Its 3,561 loci from NCBI, ENA, JGI and Logan are
  not published. This re-run uses GTDB species representatives, and for
  finding 10 the other GTDB genomes of the same species. No JGI or Logan
  data. That is why finding 10 has so few loci.
- **The page's "sensor" definition.** The page defines sensor genes by Pfam
  signalling domains and finds their relatives with DIAMOND. Finding 8 takes
  the repeat-bearing genes directly and uses MMseqs2.
- **The comparison within cultures** and the 71 control pairs of AAG repeats.

## Limitations

- **Not independent data.** Same genome collection as the page; the gene
  model comes from one of the page's seed genes. Agreement shows the counts
  can be recomputed, not that new data confirm them.
- **The gene model is mine.** It finds 205 genomes where the page has 165.
  The headline holds under the strict rule (146 of 157) and the loose one.
  The model was built from six Burkholderiales proteins, so distant copies
  score low; some "partial matches" may be full copies it reads poorly, and
  some real copies may be missed altogether.
- **Controls are defined by absence.** A control genome is one where the
  search found nothing. Most are incomplete assemblies, so a control can lack
  the gene only because that piece was not assembled. This would make the
  controls look more like the gene genomes, not less.
- **Related genomes are not independent.** Findings 2 and 4 give counts by
  family and phylum; no formal correction for shared ancestry was made, as on
  the page.
- **The half-site window was my choice.** The page says the half-site
  "precedes" or "abuts" the repeat and, for one test, allows "offsets of
  3 nt". I fixed gap 0 to 3 before the full run. The overlapping form (gap
  −2) is reported beside it.
- **Finding 10 is small.** 31 loci near the gene with identical flanks, from
  20 species; 4 or 5 loci with differing flanks. Copies were found by exact
  20-letter anchors and no insertions or deletions in the flanks, so copies
  with a nearby insertion are missed (620 of 1,490 searches found no copy).
  Copies whose repeat is not an exact run of the unit (83) are left out.
- **Codon tests.** Designed, on the page, after the motif was seen. Groups
  are few here (11 and 5), because the loci come from far fewer proteins than
  the page's.
- **No experiment.** Nothing here shows that the protein binds the half-site
  or cuts DNA.

## Reproduce

Python 3.12 with `pip install -r requirements.txt`, and
[MMseqs2](https://github.com/soedinglab/MMseqs2) (tested with release
20-ae60e). Run from the `cc228` folder. `data/` is not in the repository
except `data/_listing/`. Downloaded files are treated as untrusted, hence
`python -I`.

Unit tests (no data needed):

```
python -I scripts/test_cc228.py
```

The four Pfam profiles (needed by every gene search):

```
python -I scripts/fetch_pfam.py data
```

Census (optional: 132 GB download, about 4.5 hours; its result is
`results/full_census_candidates.tsv`, and the listings it leads to are
already in `data/_listing/`). Needs GTDB's `sp_clusters_r232.tsv` and
`bac120_taxonomy_r232.tsv.gz` (from the release 232 folder of
data.gtdb.ecogenomic.org) in `data/gtdb/`:

```
python -I scripts/census_stream.py https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps/gtdb_proteins_aa_reps_r232.tar.gz data data/_listing data/census 4
python -I scripts/census_summary.py data/census/census_hits.tsv data/census/census_genomes.tsv data/gtdb/bac120_taxonomy_r232.tsv.gz results/full
python -I scripts/build_full_set.py data/census/census_hits.tsv data/census/census_genomes.tsv data/gtdb/sp_clusters_r232.tsv data/_listing/full_set.tsv
```

Main analysis (2,593 genomes, 2.3 GB; about 40 minutes on 6 cores):

```
python -I scripts/fetch_genomes.py data/_listing/full_set.tsv data data/_listing/fetch_log_full.tsv
python -I scripts/scan_genomes.py data/_listing/full_set.tsv data 6
python -I scripts/find_gene.py data/_listing/full_set.tsv data data/_listing 6
python -I scripts/collect.py data/_listing/full_set.tsv data results/full
python -I scripts/halfsite_stats.py data/_listing/full_set.tsv results/full 200
python -I scripts/locus_counts.py data/_listing/full_set.tsv results/full
python -I scripts/group_test.py results/full PATH_TO_MMSEQS data/tmp_mmseqs 200
python -I scripts/codon_tests.py results/full data 200
python -I scripts/planted_control.py data/_listing/full_set.tsv data results/full_planted.tsv 300
python -I scripts/homolog_regions.py data/_listing/full_set.tsv results/full data PATH_TO_MMSEQS data/tmp_homolog
```

Length comparison (533 more genomes, 0.5 GB; the first command re-creates
the listing and needs GTDB's `sp_clusters_r232.tsv`):

```
python -I scripts/build_strain_set.py results/full data/gtdb/sp_clusters_r232.tsv data/_listing/full_strains.tsv
python -I scripts/fetch_genomes.py data/_listing/full_strains.tsv data data/_listing/fetch_log_full_strains.tsv
python -I scripts/scan_genomes.py data/_listing/full_strains.tsv data 6
python -I scripts/find_gene.py data/_listing/full_strains.tsv data data/_listing 6
python -I scripts/strain_copies.py data/_listing/full_strains.tsv results/full data results/full_strain_copies.tsv 6
python -I scripts/strain_pairs.py results/full_strain_copies.tsv results/full
```

Second program and the checks:

```
python -I scripts/recount_independent.py run data/_listing/full_set.tsv data results/full_genes.tsv data/_listing/full_strains.tsv data/recount/full_repeats.tsv > data/recount/full_counts.txt
python -I scripts/compare_recount.py results/full data/recount/full_repeats.tsv data/recount/full_counts.txt > results/recount_comparison.txt
python -I scripts/check_readme.py
```

The same commands with `small_set.tsv`, `small_strains.tsv` and the prefix
`results/small` run the 84-genome trial set (67 MB) in a few minutes.
`scripts/build_small_set.py` and `scripts/build_profiles.py` re-create the
trial listing and the two profiles.

## Files

- `scripts/ssr.py` — repeats, half-sites, shuffles, codon permutation.
- `scripts/scan_genomes.py`, `find_gene.py`, `genedef.py`, `collect.py` —
  genes, repeats and the gene search for each genome; the gene rules; the
  joined tables.
- `scripts/census_stream.py`, `census_summary.py`, `build_full_set.py`,
  `build_strain_set.py`, `build_small_set.py`, `build_profiles.py`,
  `fetch_genomes.py`, `fetch_pfam.py` — the census, the listings, the
  profiles, the downloads.
- `scripts/halfsite_stats.py`, `locus_counts.py`, `group_test.py`,
  `codon_tests.py`, `homolog_regions.py`, `planted_control.py` — findings 2
  to 9 and 11.
- `scripts/strains.py`, `strain_copies.py`, `strain_pairs.py` — finding 10.
- `scripts/recount_spec.md`, `recount_independent.py`, `compare_recount.py` —
  the second program, its specification and the comparison.
- `scripts/test_cc228.py` — 38 unit tests. `scripts/check_readme.py` —
  recomputes the numbers in this README from the result tables.
- `data/_listing/` — genome listings with GTDB taxonomy, download logs with
  checksums, and the two profiles (`cc228_dbd.hmm`, `cc228_nuc.hmm`).
- `results/full_*.tsv` — the result tables; `results/small_*.tsv` — the
  trial set; `results/recount_comparison.txt` — output of the comparison.

## Method notes

**Repeats.** A repeat is a longest possible stretch in which every letter
equals the letter one unit-length later, for unit lengths 2 to 12, at least
two full units and at least 15 letters long (20 for the counts above). The
unit must not itself be a shorter word repeated. Its class is the
alphabetically smallest of all rotations of the unit and of its reverse
complement.

**Half-site.** The repeat is read on the strand where its class reads
forward. TTGC or TTGA ending 0 to 3 letters before the repeat is a half-site
in the main reading.

**The gene.** One seed protein (*Sulfuriferula plumbiphila*, record
NZ_AP021884.1, 411 amino acids) was cut where Pfam's sigma-54 DNA-binding
profile ends. Each part was grown into a profile by iterative search
(jackhmmer) over the trial set's proteins, leaving out proteins with
sigma-54's activator-interacting or core-binding domain. A protein is the
gene when both parts match (main rule), it is 280 to 700 amino acids long,
and it lacks those two sigma-54 domains, as on the page. A single part is not
enough: unrelated GIY-YIG nucleases reach 40 to 50 bits on the nuclease part
alone, and real sigma-54 fragments reach 150 on the other.

**Genes.** Predicted with pyrodigal, trained per genome (metagenome mode for
genomes under 100 kb).

**Controls.** For each family with gene genomes, 12 gene-free
representatives per gene genome, drawn at random with a fixed seed from the
family, then from the rest of the order when the family runs out.

**Shuffles.** The last 50 letters before the repeat are shuffled, keeping the
count of every neighbouring letter pair (or of single letters, in the
tables); the repeat stays.

**Codon shuffle.** Within the gene that holds the repeat, codons for the same
amino acid are swapped at random (bacterial genetic code), except the codons
that overlap the repeat and the stop codon.

**Groups.** MMseqs2 `easy-cluster` at 40% and at 85% identity, over all
copies passing the main rule.

**Copies in other genomes.** A copy is a place where the 150 letters before
the repeat and the 150 after it are both found, in order, with at most 30
differences in all and no insertions or deletions, and up to 1,500 letters
between them.

**Tests.** Fisher's exact test and a Woolf interval for odds ratios (0.5
added to every cell when one is empty); Wilcoxon signed-rank test across
groups.

The analyses were scripted with AI assistance (Claude Code).

Author: Daniel Veljjanoski.
