# Specification for an independent recount

This text is the whole brief for a second program, written without sight of
the main scripts. Its counts are compared with the main ones by
`compare_recount.py`. Nothing here is code; every rule is stated in words.

## Inputs

- `LIST.tsv`: tab-separated with a header; the column `accession` names the genomes.
- `DATA_DIR/genomes/<accession>/` holds exactly one file ending in
  `_genomic.fna.gz`, a gzip FASTA. A contig's name is its header line up to
  the first white space, without `>`. Read the letters in upper case. Skip a
  genome whose folder or file is missing.
- `GENES.tsv`: tab-separated with a header. Columns used: `accession`, `gene`,
  `contig` (contig name), `start`, `end`, `strand` (`+` or `-`), `intact`
  (`1` or `0`). `start` is the 0-based position of the gene's first letter on
  the forward strand of the contig and `end` is one past its last, whichever
  strand the gene is on. Use only rows with `intact` = `1`.
- `GROUPS.tsv`: tab-separated with a header. Columns used: `accession`, `gene`,
  `array_associated` (`1` or `0`), `label` (`marine`, `chryseo` or `other`).
  One row per intact gene.

All positions below are 0-based on the forward strand unless said otherwise.

## Part A: repeats

Five 16-letter sequences, in this order, in two classes:

1. `AAAGTTCAAATAAACG` (marine)
2. `AAAGTTCAAATAAAGG` (marine)
3. `AAAGTTCAATAAAACG` (marine)
4. `AAAATCTCAAAAAACG` (chryseo)
5. `ATAATCTCAAAAAACG` (chryseo)

A *candidate* is a place where one of the five matches a contig with at most
two mismatches and no gaps, on either strand, and the two letters that follow
it on its own strand are `AT`. A letter other than A, C, G, T never matches.
On the forward strand the candidate's footprint is the 16 letters plus the
`AT`: 18 letters starting at the match. On the reverse strand the forward
sequence shows `AT` (reverse-complemented, so again `AT`) first and then the
reverse complement of the 16 letters; the footprint is again those 18 letters,
and the candidate's *start* is the forward position of the footprint's first
letter. A candidate needs all 18 letters on the contig.

At one start and strand keep only the sequence with the fewest mismatches
(ties: the earlier in the list above). That gives each candidate a class.

Within one contig no two repeats may share a letter. Sort the candidates by
mismatches (fewest first), then by start (lowest first), then forward strand
before reverse; go through them in that order and accept a candidate unless
its footprint shares a letter with an already accepted one (footprints that
only touch do not share a letter). The accepted candidates are the *repeats*.

## Part B: arrays

Within one contig and one strand, sort the repeats by start. Chain
neighbouring repeats while the next start is at most 4,000 letters after the
previous start. A chain of three or more repeats is an *array*. Repeats on the
other strand lying in between do not interrupt a chain. An array's repeats
are read in the direction of their strand: its *first repeat* is the one with
the lowest start on the forward strand and the one with the highest start on
the reverse strand.

## Part C: repeats around genes

For an intact gene on the forward strand, the *downstream window* is the 8,000
letters after the gene's last letter and the *upstream window* is the 8,000
letters before its first. For a gene on the reverse strand the two are
swapped (downstream lies at lower positions). A repeat counts for a window
only if all 18 letters of its footprint lie inside it. A repeat is *same* when
it is on the gene's strand, *anti* otherwise. So each repeat near a gene is
one of `dn_same`, `dn_anti`, `up_same`, `up_anti`, or is not counted (too
far, or touching the gene). A repeat near two genes counts for both.

A gene has *complete flanks* when the contig has at least 8,000 letters before
the gene's start and at least 8,000 after its end.

Report, over intact genes with complete flanks: the number of genes and the
four totals, for three sets: all of them; those with `array_associated` = 1;
those with `array_associated` = 0.

## Part D: genes upstream of arrays

For each array, the *upstream stretch* is the 10,000 letters before the first
repeat's footprint, in the array's reading direction (lower positions for a
forward-strand array, higher positions for a reverse-strand one). The array is
*assessed* when all 10,000 letters are on the contig. An intact gene is
*upstream of the array* when it lies wholly inside that stretch, on either
strand. Report the number of arrays, of assessed arrays, and of assessed
arrays with at least one intact gene upstream.

## Part E: half-site upstream of genes

For each intact gene take the 400 letters before its first letter on its own
coding strand (for a reverse-strand gene: the 400 forward letters after `end`,
reverse-complemented). Skip the gene if the contig has fewer than 400 there.
Call the reverse complement of those 400 letters `away`: it is the opposite
strand read away from the gene, and its first letter is the one next to the
gene. Search `away` from its 61st to its 200th letter (0-based slice 60 to
200) for each of the five sequences with at most three mismatches, no gaps;
the 16 letters of a match must all lie inside that stretch. `AT` after the
match is not required.

A gene *has a marine match* if any of sequences 1-3 matches, *has a chryseo
match* if 4 or 5 matches. Report, for four groups of genes (GROUPS.tsv:
`array_associated` = 1 with label marine; = 1 with label chryseo; = 1 with
label other; `array_associated` = 0): the number of genes searched, the number
with a marine match, the number with a chryseo match.

## Part F: copies of cassettes

An *anchor* is a repeat together with the 330 letters before its footprint
and the 330 after it, all read in the repeat's own direction (for a
reverse-strand repeat, reverse-complement). Its *before window* is the letters
101 to 300 counted backwards from the repeat's first letter (200 letters; the
letter next to the repeat is number 1). Its *after window* is the letters 101
to 300 after the `AT`. An anchor is *usable* when the contig holds all 330
letters on both sides and both windows contain only A, C, G, T.

Sort the usable anchors by accession, contig name, start, strand (`+` before
`-`) and drop any anchor whose 678 letters (330 + 18 + 330, in reading
direction) are identical to those of an earlier one; the earlier one (a
*unique anchor*) remembers the accessions of all the anchors dropped in its
favour, together with its own.

Two anchors *match* when their after windows share at least 30 15-letter
words at one and the same offset difference (word at offset a in one window
equal to the word at offset b in the other, with a - b the same for all 30).
A *family* is a set of anchors connected through matches (single linkage;
matches between anchors of the same genome count for linkage).

A *qualifying pair* is two unique anchors that match directly, come from
different genomes, and whose before windows share no 12-letter word at any
offsets (both read in the repeats' direction). "From different genomes" means
that some accession remembered by the one differs from some accession
remembered by the other; only when both remember one and the same single
accession is the pair not allowed.

Run this for two sets of anchors, each on its own:

- `marine_all`: every repeat of class marine;
- `marine_arrays_no_next`: marine repeats that belong to an array and have no
  further repeat (any class, either strand, same contig) whose footprint
  overlaps the 320 letters after their `AT`.

For each set report: the number of unique usable anchors; the number of
families with at least two anchors; the number of families with at least one
qualifying pair; the number of qualifying pairs; and, taking in each family
with a qualifying pair the *first* one (number the unique usable anchors in
their sorted order; a pair is its two numbers, smaller first; the first pair
is the smallest by first number, then second), the number of equal letters and
of compared letters over (a) the 10 letters just before the repeat and (b) the
7 letters just after the `AT`, compared at equal distance from the repeat
without gaps; skip a position where either letter is not A, C, G or T.

## Output

Write `RESULTS_DIR/<tag>_recount.tsv`, tab-separated, header `key<TAB>value`,
with these keys (integers):

- `genomes`, `repeats`, `repeats_marine`, `repeats_chryseo`, `arrays`,
  `repeats_in_arrays`, `genomes_with_arrays`
- for S in `all`, `assoc`, `notassoc`: `loci_S`, `dn_same_S`, `dn_anti_S`,
  `up_same_S`, `up_anti_S`
- `arrays_assessed`, `arrays_assessed_with_gene_upstream`
- for G in `assoc_marine`, `assoc_chryseo`, `assoc_other`, `notassoc`:
  `halfsite_genes_G`, `halfsite_marine_G`, `halfsite_chryseo_G`
- for X in `marine_all`, `marine_arrays_no_next`: `anchors_X`, `families2_X`,
  `families_pair_X`, `pairs_X`, `first_equal_before_X`,
  `first_compared_before_X`, `first_equal_after_X`, `first_compared_after_X`

and `RESULTS_DIR/<tag>_recount_genomes.tsv` with one row per genome:
`accession`, `repeats`, `repeats_marine`, `repeats_chryseo`, `arrays`,
`repeats_in_arrays`.

## Running

`python -I recount_independent.py LIST.tsv DATA_DIR GENES.tsv GROUPS.tsv RESULTS_DIR TAG`

Python 3.12 with numpy only. At most 3 worker processes. It has to cope with
about 6,200 genomes of about 4 million letters each in an hour or two.
