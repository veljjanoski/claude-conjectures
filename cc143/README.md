# Independent re-run of Claude Conjecture #143

An independent computational check of one entry in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog:

> [#143](https://conjectures.claude.com/genome-gazing/143) — Many Asgard
> archaea encode a permuted 5S rRNA that may be circularized after
> transcription

This repository is not affiliated with Anthropic. It re-runs the page's two
main analyses (the search of archaeal genomes for the rearranged gene, and the
count of RNA reads that join the gene's end to its start in two cultured
strains) with code written from the page's description, not from the page's
program. The data are the page's own public data, so this is a re-analysis
with independent code, not a replication on new data. My background is
software engineering, not biology: the counts are reproducible, and the
biological interpretation is left to specialists.

**In short.** Both parts that were re-run reproduce: the genome counts, and
the junction reads in the two cultured strains. The page's other evidence
that the joining happens after the gene is copied into RNA (its search of
public sequencing runs) was not re-run.

*The genomes.* A permuted 5S gene is found in 245 of 367 Asgard genomes with a
5S gene (page: 235 of 347) and in 1 of 3,242 genomes of other archaea (page: 0
of 3,198). That one is most likely a gene cut off by the end of a contig; with
whole genes only it is 0 of 2,334. The spread over the Asgard groups is the
page's: 79 of 81 in the Heimdall group (page: all 80), none in the four groups
the page names. Two things the page does not say came out of the re-run. With
my profile its rule, taken word for word, also calls two ordinary genes in a
row "permuted" (30 genomes outside Asgard), so I added a guard. And how many
Asgard carriers are found depends on the profile used (142 to 245). The re-run
also puts a size on a limitation the page states ("searches that miss genes
permuted at certain positions"): outside Asgard, a planted gene whose break
lies at position 65 or later is mostly missed. So "none outside Asgard" holds
for genes permuted the way most Asgard ones are.

*The RNA.* In the two culture runs, read in full, all four permuted 5S RNAs
have reads that run from the gene's end into its own start, and the circles
are 112 to 114 letters long, as on the page. The page's three-site test calls
a circle for the same three RNAs. The controls are not joined: 0 of 254 and 0
of 127 reads for the methanogen's ordinary 5S RNA, 0 for RNase P RNA in both
strains, 3 of 40,543 for the SRP RNA candidate of HC1. The SRP RNA candidate
of SC1 is joined end to start in 71% of the reads that reach its end, which
the page also notes. 63,103 junction reads link a gene's end to its own start;
136 have letters of the other gene right after the end, none for more than 24
letters (page: all but 1 of 28,741).

A second program, written by a separate AI session from my description in
words (so the same method idea and the same profile, but other code), gives
the same call for 4,240 of the 4,262 genomes and junction counts about 2% to 6%
lower (it allows no wrong letter). None of this shows that the RNA is a circle
in the cell: like the page, it shows what is in the genomes and in the
sequencing libraries.

## Terms

- **5S rRNA**: a small RNA, about 120 letters long, that is part of the
  ribosome (the cell's protein-making machine). Its gene is normally read
  from the RNA's first letter to its last.
- **Permuted gene**: a gene in which the second part of the RNA comes first.
  If the RNA made from it has its end joined to its start, the two parts are
  back in order and the RNA is a closed ring (a **circle**).
- **Asgard archaea**: a group of microbes, the closest known relatives of
  the cells of animals, plants and fungi. **GTDB** is a public catalog that
  sorts microbial genomes into species, genera and larger groups.
- **Profile**: a statistical description of what 5S genes look like, one
  position per letter of the RNA (120 positions here). A search with it
  reports **hits** with a score in **bits** (higher is better) and an
  **E-value** (the number of hits that good expected by chance; lower is
  better). A **duplicated profile** is the profile written twice in a row:
  an ordinary gene lines up with one copy, a permuted gene lines up across
  the middle.
- **Contig**: one continuous piece of an assembled genome. Most of these
  genomes are in hundreds of pieces. A gene at a **contig end** may be cut
  off there.
- **Tandem pair**: two genes in a row, one right after the other.
- **Read**: one sequenced stretch of RNA, here up to 151 letters. Reads come
  in **pairs** from the two ends of one RNA fragment. In these libraries the
  second read of a pair has the RNA's own sequence (the **sense** read).
- **Junction read**: a read that runs to the end of the permuted gene and
  goes on at its start, as a read from a circle would.
- **Loop C, GAA bulge, closing loop**: three places in the folded 5S RNA.
  The closing loop is where the ordinary RNA's two ends would be; in a
  permuted gene it lies in the middle.
- **RNase P RNA, SRP RNA**: two other small RNAs, used as controls that
  should not be joined end to start.

## Findings

All numbers are in `results/`; `scripts/check_readme.py` recomputes the ones
quoted here.

### The genome search

**1. The headline counts reproduce.** The same GTDB release (232) was
searched: every Asgard species (400 genomes) and two species from every genus
of the other archaea (3,859 genomes in 24 phyla; the page has 3,856, and does
not say which two per genus it took, so the lists need not be the same).

| | Page | Re-run |
|---|---|---|
| Asgard genomes with a 5S gene found | 347 of 400 | 367 of 400 |
| of them with a permuted gene | 235 (68%) | 245 (67%) |
| Other archaea with a 5S gene found | 3,198 of 3,856 | 3,242 of 3,859 |
| of them with a permuted gene | 0 | 1 |

The one genome outside Asgard (GCA_902795935.1, a Methanobacteria) is most
likely not a real exception: its hit starts 1 letter from the end of a contig,
at profile position 23, so the gene's start is cut off there, and it has only
11 positions past the middle of the duplicated profile. The genome's other 5S
hit is cut off by a contig end at nearly the same position. If only whole
genes are counted (at least 100 of the 120 positions), the result is 242 of
354 Asgard genomes and 0 of 2,334 others. If genes at a contig end are left
out, it is 237 of 353 and 0 of 3,128.

The profile is not the page's (the page does not publish it). It was built
here from Rfam's 5S family and the Asgard genomes themselves, as described
under Method notes, and is saved in `results/profiles/`.

**2. With my profile, the page's rule taken word for word also calls ordinary
tandem pairs permuted.** The page: "Hits scoring at least 25 bits were counted
as permuted when 40 profile positions from the 3′ part came before 8 of the
first 19 positions." Two ordinary genes in a row satisfy that sentence too:
the first gene fills one copy of the profile and the start of the second gene
fills the start of the next copy. Applied as written to my hits, the rule
calls 31 of the 3,242 other genomes permuted (30 of them through two genes in
a row, most in Thermoproteota and Methanobacteriota), not the page's 0. This
re-run adds a guard that the page does not describe: a hit is not permuted if
it already contains the start of a gene before the middle, or if the part
after the middle repeats the part before it. With the guard the count outside
Asgard is 1, and the Asgard count is unchanged (242 without joining of split
hits, 245 with it). The page does not say what prevents this in its own
search; it mentions that "one carrier was assigned by inspection" and nothing
more.

**3. The counts barely move when the thresholds are changed.** (The profile
matters more: finding 6.)

| Reading | Asgard, permuted of found | Others, permuted of found |
|---|---|---|
| Main (25 bits, 40 and 8 positions, guard, split hits joined) | 245 of 367 | 1 of 3,242 |
| Rule as written (no guard, no joining) | 242 of 367 | 31 of 3,242 |
| Guard, but split hits not joined | 242 of 367 | 1 of 3,242 |
| Split hits joined only from pieces that pass E ≤ 0.05 | 245 of 367 | 1 of 3,242 |
| 20 bits instead of 25 | 245 of 367 | 1 of 3,242 |
| 30 bits | 245 of 367 | 1 of 3,242 |
| 40 bits | 237 of 367 | 0 of 3,242 |
| 30 positions before the middle instead of 40 | 246 of 367 | 2 of 3,242 |
| 50 positions | 244 of 367 | 1 of 3,242 |
| 4 of the first 19 positions instead of 8 | 245 of 367 | 2 of 3,242 |
| 12 of the first 19 | 245 of 367 | 0 of 3,242 |
| E ≤ 0.001 instead of 0.05 | 245 of 363 | 1 of 3,211 |
| E ≤ 1 | 245 of 369 | 1 of 3,309 |
| Whole genes only (100 of 120 positions) | 242 of 354 | 0 of 2,334 |
| No genes at a contig end | 237 of 353 | 0 of 3,128 |
| Any break position (8 positions on each side of the middle) | 259 of 367 | 184 of 3,242 |

The last row shows why the rule has a window. Without it, any hit with 8
positions on each side of the middle counts, wherever it starts, and 184 other
genomes are called. So the search can only see permutations whose break lies
in a certain part of the gene (finding 7).

**4. The spread over the Asgard groups reproduces.** The page: carriers
"accounted for all 80 genomes with a 5S gene in the Heimdall branch", and
"were not found in Thorarchaeia, Hermodarchaeia, Sifarchaeia, or
Promethearchaeaceae".

| Group (GTDB class) | Genomes | With a 5S gene | Permuted |
|---|---|---|---|
| Heimdallarchaeia | 83 | 81 | 79 |
| Lokiarchaeia | 161 | 144 | 129 |
| of which family Promethearchaeaceae | 14 | 12 | 0 |
| Thorarchaeia | 87 | 82 | 0 |
| Hermodarchaeia | 19 | 18 | 0 |
| Sifarchaeia | 6 | 4 | 0 |
| Njordarchaeia | 14 | 12 | 12 |
| Jordiarchaeia | 11 | 10 | 10 |
| Odinarchaeia | 7 | 6 | 6 |
| Baldrarchaeia | 5 | 4 | 3 |
| Atabeyarchaeia | 3 | 3 | 3 |
| Wukongarchaeia | 3 | 2 | 2 |
| Asgardarchaeia | 1 | 1 | 1 |

In Heimdallarchaeia it is 79 of 81, not all. The two others have only a
piece of a gene (46 and 53 of the 120 positions, one of them at a contig
end), which cannot show whether the gene is permuted. With whole genes only
it is 77 of 77. The four groups without carriers have none here either, in
116 genomes with a 5S gene. All 14 carrier genomes the page lists, and
*Kariarchaeum pelagium*, are carriers here.

**5. Assembly errors are unlikely to explain the calls.** The page
names this as a limitation: "Errors in genome assembly or binning could mimic
a permutation, although three complete genomes carry the permuted gene."

- The three complete genomes (*Odinarchaeum yellowstonii* and the cultured
  strains HC1 and SC1) carry it here too. So do 5 of the 7 other Asgard
  genomes that GTDB lists as complete; the other 2 are in Promethearchaeaceae.
- In 237 of the 245 carrier genomes at least one permuted gene lies away from
  any contig end or gap. In 8 the only permuted gene is within 10 letters of
  one. Over all 263 permuted genes the median distance to the nearer contig
  end is 4,743 letters.
- Carrier genomes are a little more complete and a little more contaminated
  than the others: median completeness 91.0% and
  contamination 4.4% (CheckM2 values from GTDB), against 87.8% and 3.9% for
  Asgard genomes with only an ordinary gene. Among the 86 high-quality Asgard
  genomes with a 5S gene (completeness at least 90%, contamination at most
  5%), 57 are carriers (66%). Among the 131 with contamination above 5%,
  98 are (75%). Overall it is 67%.

This does not rule out an assembly error in any single genome.

GTDB's own count of 5S genes is 0 for 241 of the 245 carrier genomes, and
also for 80 of the 122 Asgard genomes with only an ordinary gene. So the
usual gene finder misses most Asgard 5S genes, and nearly all permuted ones.

**6. How many Asgard carriers are found depends on the profile; that there
are almost none elsewhere does not.**

| Profile | Asgard, permuted of found | Others, permuted of found |
|---|---|---|
| Main: built from Asgard 5S genes, permuted ones put back in order | 245 of 367 | 1 of 3,242 |
| Built only from Asgard genes found in ordinary order | 142 of 342 | 2 of 3,230 |
| Rfam's 5S family alone (no Asgard-specific step) | 184 of 355 | 2 of 3,214 |

Every Asgard genome called permuted with one of the other two profiles is
also called with the main one. With the other profiles some of the missing
genes are found but score under 25 bits: at 20 bits the counts are 165 and 204,
which is a fifth to a third of the shortfall.
Outside Asgard, the three profiles together call 4 genomes; 3 of them are
not called with the main profile. 3 of the 4 hits
are genes cut by a contig end or a gap, and the fourth (in a *Methanoculleus*
genome, with the Rfam profile only) is a whole ordinary gene with a partial
second match in front of it.

**7. A permuted gene planted in a genome outside Asgard is found, if its
break is where the Asgard breaks are.** To test whether "none outside Asgard"
could just mean "the search cannot see them there", each genome's own
ordinary 5S gene was cut at a chosen position, the two parts were swapped,
and the result was put into the same genome at a random place. The whole
genome was then searched again. 2,293 genomes outside Asgard have a
near-complete ordinary gene to do this with.

| Planted in genomes outside Asgard | Called permuted |
|---|---|
| Break at position 15 | 76.7% |
| Break at position 30 | 96.3% |
| Break at position 47 | 95.9% |
| Break at position 47, with 4 extra letters between the parts | 96.9% |
| Break at position 65 | 39.2% |
| Break at position 80 | 11.7% |
| Break at position 95 | 1.3% |
| Break at position 105 | 0.4% |
| The ordinary gene, unchanged | 0.1% (2 of 2,293) |
| Two ordinary genes in a row | 0.2% (4 of 2,293) |
| Two ordinary genes 20 letters apart | 0.0% |

Of the 263 permuted genes found in Asgard genomes, 190 start at profile
positions 42 to 48 and 45 at positions 29 to 36; the largest is 77. So a gene
permuted the way most Asgard genes are would have been found in about 96% of
these genomes. For a break at position 47, the lowest among phyla with at
least ten such genomes is Aenigmatarchaeota, 65 of 80; every other such phylum
is at 90% or more. One phylum with two genomes (JAADCQ01) has 1 of 2. A gene
permuted further along would mostly be missed outside Asgard. The page states
this limitation ("searches that miss genes permuted at certain positions");
for this re-run's search the table above gives its size. A second random draw
of places gave the same figures to within one point for the genomes outside
Asgard (`results/planted_summary.tsv`).

In Asgard genomes the same search sees further: a gene planted with its break
at position 65 is found in 92% of 112 genomes, and at position 80 in 77% (79%
in the second draw). As a check of the caller itself, an Asgard permuted gene
put back in order and planted in its own genome is never called permuted (0 of
239); planted as found, it is called permuted in 237 of 239.

The control has limits. It covers only the 2,293 genomes that have a
near-complete ordinary gene. And a planted gene is the genome's own gene cut
cleanly; a gene permuted long ago would have gathered changes that this does
not imitate.

**8. A second program, written without sight of the first, gives the same
call for 4,240 of the 4,262 genomes.** It was written by a separate AI
session from a description in words (`scripts/recount_spec.md`) and works
differently: it uses the ordinary, single profile, and for a hit that covers
only part of a gene it moves the letters next to it to the other side and
searches again. If the rearranged stretch then fits the profile as one gene
(the page's thresholds, and a score at least 3 bits above the partial
hit's), the gene is permuted. The description is mine and includes the
guard of finding 2, so what is independent is the code and the way of
searching, not the idea.

| | First program | Second program | Both |
|---|---|---|---|
| Asgard genomes with a permuted gene | 245 | 241 | 240 |
| Other genomes with a permuted gene | 1 | 3 | 0 |
| Other genomes with a permuted gene away from contig ends | 0 | 0 | 0 |

The 22 differences are listed in `results/recount_disagreements.tsv`. Of the 5
Asgard carriers that only the first program finds, 4 have a gene with a long
insertion or overlapping ends (hits of 145 to 158 letters), which the second
program's method does not handle, and 1 is a gene at a contig end. The one
that only the second finds has its break at position 65; there the first
program's alignment has only 34 positions before the middle, where 40 are
needed. The 4 calls outside Asgard (1 and 3) are
all genes cut by a contig end.

### The RNA reads of the two cultured strains

Both runs were read completely: 78,858,531 read pairs for strain HC1
(DRR620298) and 241,530,934 for strain SC1 (DRR620299), with the md5 of all
four files matching the archive's. Each strain has two permuted 5S genes in
a row; "gene 1" is the first.

**9. All four permuted 5S RNAs have reads that run from the gene's end into
its own start; the circles are 112 to 114 letters.** The page: "Reads from
all four RNAs assembled into circles of 112–114 nucleotides, with the end of
each RNA joined to its start in loop C".

| RNA | Circle length | Reads with exactly this junction | Junction lies between profile positions |
|---|---|---|---|
| HC1, gene 1 (the main one) | 114 | 29,118 | 34 and 35 |
| HC1, gene 2 | 114 | 246 | 31 and 32 |
| SC1, gene 1 | 114 | 16,346 | 34 and 35 |
| SC1, gene 2 | 112 | 17,211 | 34 and 35 |

No junction was assumed: the program lays each read on the genome and
reports where reads jump back. In Rfam's 5S structure, as I read it, loop C
is positions 35 to 41, so in three of the four RNAs the junction is at the
first letter of loop C. In the fourth (HC1, gene 2) it is 3 positions before
loop C on my reading, so the page's "in loop C" does not come out exactly
for that one.

The junctions are not in the genomes. The page: "The junctions are absent
from both strains' complete genome assemblies". Here the words of 30 and of
40 letters across each of the four junctions occur in 0 places in the three
culture genomes, on either strand, while a word from inside each circle
occurs once, in its own genome (`results/rna_junction_in_genome.tsv`).

**10. The page's three-site test calls a circle for the same three RNAs.**
The page counts, in 2 million read pairs, the sense reads that cross the
junction, the GAA bulge and the closing loop, and calls a circle "if the
lowest count reached one-quarter of the highest and at most one-fifth of
reads started within 2 nucleotides of the closing loop's 3′ side". Here, in
the first 2 million read pairs of each run:

| RNA | Sense reads | Cross the junction | Cross the GAA bulge | Cross the closing loop | Lowest / highest | Start at the ordinary 5′ end | More than one turn | Circle called |
|---|---|---|---|---|---|---|---|---|
| HC1, gene 1 | 556 | 374 (67%) | 225 | 471 | 0.48 | 1.2% | 139 (25%) | yes |
| SC1, gene 1 | 127 | 79 (62%) | 78 | 90 | 0.87 | 10.5% | 20 (16%) | yes |
| SC1, gene 2 | 101 | 72 (71%) | 73 | 54 | 0.74 | 3.3% | 15 (15%) | yes |

For HC1's main RNA the page has 983 sense reads, of which 675 (69%) cross the
junction and at least 171 go round more than once. The share that crosses the
junction is similar here (67% against 69%), and more reads go round more than
once (25% against the page's "at least" 17%). The number of reads differs; the
page does not say which 2 million pairs it took. Over the whole runs the
counts are 20,248 reads with 13,181 (65%) crossing and 5,006 (25%) going round
more than once for HC1 gene 1; 12,820 with 7,921 (62%) for SC1 gene 1; 10,814
with 8,264 (76%) for SC1 gene 2.

The call holds in three other stretches of 2 million pairs and in the whole
runs (`results/rna_site_variants.tsv`). Two things are close to a cutoff. For
HC1 the ratio falls from 0.48 to 0.30 and 0.28 when a read must have 16 or 20
letters on each side of a site instead of 12 (cutoff 0.25; 0.26 on the whole
run at 20). Looking at the reads, many HC1 reads end or begin close to the GAA
bulge, which would explain it. And for SC1 gene 1, 10.5% of the reads start at
the ordinary 5′ end (14.1% over the whole run; cutoff 20%). HC1's second RNA
has too few reads for the test in 2 million pairs (5); over the whole run it
has 249, of which 120 cross the junction.

**11. The control RNAs are not joined, except the SRP RNA candidate of SC1,
which the page also reports.** Counted over the whole runs: sense reads that
reach within 15 letters of the RNA's 3′ end, and how many of them go on at
the RNA's own start.

| Control RNA | Reads reaching the 3′ end | Joined to its own start |
|---|---|---|
| Methanogen's ordinary 5S RNA, HC1 run | 254 | 0 |
| Methanogen's ordinary 5S RNA, SC1 run | 127 | 0 |
| RNase P RNA of HC1 | 5,180 | 0 |
| RNase P RNA of SC1 | 46,659 | 0 |
| Methanogen's RNase P RNA, HC1 run | 128 | 0 |
| Methanogen's RNase P RNA, SC1 run | 59 | 0 |
| Methanogen's SRP RNA, HC1 run | 571 | 0 |
| Methanogen's SRP RNA, SC1 run | 1,376 | 0 |
| SRP RNA candidate of HC1 | 40,543 | 3 (0.01%) |
| SRP RNA candidate of SC1 | 2,129,996 | 1,515,573 (71%) |

The page's cutoff for the methanogen's 5S RNA (joined in under 2%) is met with
0 of 254 and 0 of 127; the page has 0 of 239 read pairs, and counted in pairs
it is 275 here in the HC1 run and 144 in the SC1 run. For HC1's SRP RNA the
page has "0 junctions beside 46,496 read pairs near its end"; here 48,768
pairs reach the end of the candidate and 6 reads are joined to its start. The
page's "SC1's unpermuted SRP RNA appears circular" reproduces strongly for my
candidate: it is a 307-letter RNA with 3.2 million end-to-start junction
reads. For the two candidates the ends were taken from the reads, since they
are not annotated (see Limitations); for the other rows they are the annotated
ends. With ends taken from the reads those rows change in number but stay at 0
joined (`results/rna_controls.tsv`).

**12. Nearly all junction reads link a gene's end to its own start. No read
follows the other gene for more than 24 letters.** The two genes of a strain
lie in a row, so a transcript of both, cut and joined from the first gene into
the second, would also give a junction. The page: "this product was not found,
and all but 1 of 28,741 sequenced junctions instead linked the end of a gene
to its own start".

| Reads that go from a gene's end… | HC1 | SC1 |
|---|---|---|
| to its own start | 29,458 | 33,645 |
| to the other gene's start, where both genes have the same letters | 0 | 758 |
| to the other gene's start, differing only in adapter letters | 0 | 210 |
| to the other gene's start, with letters of the other gene | 23 | 113 |

In SC1 the two genes start with the same 14 letters, so a read that ends
within them cannot be given to either gene; these 758 are most likely
ordinary own-start reads. That leaves 136 reads (0.2% of 63,239) with
letters of the other gene after the junction. They are not the two-gene
product: none follows the other gene for more than 24 letters, and all 34
that are long enough to tell return to the first gene (the other 102 end
there). What they are I
cannot say (copies mixed between the two similar RNAs when the library was
made would look like this). So the page's point holds, though "all but 1"
does not come out word for word. Counted in read pairs, 31,694 link a gene's
end to its own start; the page does not say whether its 28,741 are reads or
pairs.

One more kind of read, not on the page: in 561 reads the circle's letters
are missing and the letters before and after it are joined (100 in HC1, 461
in SC1). That is the other piece one would expect if the circle is cut out
of a longer transcript.

**13. The second program counts the same junctions.** It does no alignment:
it looks for the exact 30-letter word made of the last 15 letters of a
circle and the first 15.

| RNA | Second program | First program, reads with 15 letters on each side |
|---|---|---|
| HC1, gene 1 | 24,918 | 26,498 |
| HC1, gene 2 | 231 | 241 |
| SC1, gene 1 | 15,110 | 15,522 |
| SC1, gene 2 | 15,618 | 15,867 |

The first program reads through single wrong letters, so the second counts
about 2% to 6% fewer. The second program also counts words that run from one
gene's end into the other gene's start (12 in HC1, 272 in SC1 from gene 1
into gene 2; `results/recount_junctions.tsv`). In SC1, where the two genes
differ only at the 15th letter, it cannot tell the other gene's letters from
adapter letters, so the 272 cannot be set against the last row of finding
12.

## An earlier check by someone else

Sergei L. Kosakovsky Pond's blog series on these conjectures has a post on
#143, dated 2026-12-20 (in the GitHub repository `spond/CV.js`, file
`blog/2026-12-20-asgard-permuted-circular-5s-rrna-conjecture-143.html`). As I
read it, it looks at 65 chosen genomes and finds the permuted gene only in
the Asgard ones. It counts junction reads in the same two culture runs and
in some of the public runs the page uses, with controls of its own (the
co-cultured methanogen, RNase P RNA, SRP RNA) and a comparison of junctions
to a gene's own start against junctions to the other gene. It calls the
conjecture confirmed, with a refined mechanism. It does not recount the
page's headline over the whole GTDB set and does not apply the page's
three-site test. Those two are what this re-run adds, with the planted-gene
control and the second program. Nothing here uses its code or its numbers.

## Not re-run

- The page's search of 33,602 newer GenBank genomes (507 of 837 Asgard
  genomes, and the 164 others that it places in Asgard).
- The search of public sequencing runs for 92 permuted genes (junctions in
  1,329 RNA runs against 142 DNA runs), the Hong Kong seawater reads, and the
  23 environmental runs of the page's first figure.
- The predicted RNA structures and the proposed cutting and joining enzymes.
- Whether the RNA is a circle in the cell. Like the page, this re-run only
  sees what the sequencing libraries contain.

## Limitations

- **Same data as the page.** The genomes and the two RNA runs are the page's
  own. Agreement here shows that the counts follow from those data by a second
  route. It does not test the data, and it does not show that the RNA is a
  circle in the cell.
- **The profile is mine.** The page's profile is not published. The number of
  Asgard carriers depends on the profile (142 to 245, finding 6). The main
  profile was built from the same Asgard genomes it then searches. The page
  says only "A tandemly duplicated profile of Asgard 5S genes was used".
- **A guard had to be added.** With my profile, the page's rule as written
  also calls tandem genes (finding 2). My guard and my joining of split hits
  are my own choices; the page's step, and the carrier it "assigned by
  inspection", are not described.
- **The genome lists differ a little.** 3,859 other genomes against the page's
  3,856; which two species per genus the page took is not stated, so mine were
  drawn at random with a fixed seed.
- **Only some permutations can be seen.** A break beyond about position 65 is
  mostly missed outside Asgard (finding 7). "None outside Asgard" is shown
  only for genes permuted the way most of the Asgard genes are. The planted
  control behind this covers the 2,293 other genomes with a near-complete
  ordinary gene, and its planted genes are cleaner than a real, old permuted
  gene would be.
- **Most genomes are drafts.** A genome without a 5S gene found (33 Asgard
  genomes, 617 others) may simply be missing that piece, and a permuted gene
  could be missing with it. Counts are "of the genomes with a 5S gene found",
  as on the page.
- **The second program is not fully independent.** It was written from my
  description of the method, guard included, and it searches with the same
  main profile.
- **Reads are laid by exact matching.** A junction is seen only if a read has
  at least 12 matching letters on each side of it, and reads with many errors
  are lost. The three-site count changes with the overhang asked for (finding
  10).
- **Which 2 million read pairs.** The page does not say which 2 million read
  pairs it sampled. Here it is the first 2 million of each run, with three
  other stretches as a check.
- **The three sites are my reading.** The positions of loop C, the GAA bulge
  and the closing loop were read from the structure line of Rfam's 5S family
  by me. No biologist checked them.
- **The SRP RNAs of the two strains are candidates.** They are not annotated
  in the two genomes. I located a candidate in HC1 by a weak match to Rfam's
  archaeal SRP family and by its very high read count, and the SC1 one by
  similarity to it (`data/_listing/srp_candidates.tsv`). They may not be what
  the page used.
- **Joining can be made in the test tube.** The step that copies RNA into DNA
  before sequencing can jump from one place on an RNA to another, which would
  look like a junction. The page names this limitation; nothing here removes
  it.
- **Not affiliated, not peer reviewed.** One person's re-run with AI
  assistance.

## Reproduce

Python 3.12 with pyhmmer 0.12.3. About 2.1 GB of genome downloads. The two
RNA runs (8 GB and 17 GB compressed) are read as a stream and never stored:
only the read pairs that match the target regions are kept (about 0.4 GB).
The genome steps take under an hour on 4 processor cores, the two streams
about one hour and two and a half hours.

```
pip install -r requirements.txt
python -I scripts/test_cc143.py
python -I scripts/test_recount.py
```

The genome lists, from GTDB release 232 (check the table against GTDB's
`MD5SUM.txt`), and Rfam's 5S family:

```
curl --create-dirs -o data/gtdb/ar53_metadata_r232.tsv.gz https://data.gtdb.ecogenomic.org/releases/release232/232.0/ar53_metadata_r232.tsv.gz
curl -L --create-dirs -o data/rfam/RF00001.seed.sto https://rfam.org/family/RF00001/alignment/stockholm
python -I scripts/build_listing.py data/gtdb/ar53_metadata_r232.tsv.gz data/_listing/named_genomes.tsv data/_listing
```

Genomes, each file checked against NCBI's md5:

```
python -I scripts/fetch_genomes.py data/_listing/scan_set.tsv data data/_listing/fetch_log_scan.tsv 4
python -I scripts/fetch_genomes.py data/_listing/culture_genomes.tsv data data/_listing/fetch_log_culture.tsv
```

The profiles and the genome search (findings 1–7):

```
python -I scripts/build_profile.py data/rfam/RF00001.seed.sto data/_listing/scan_set.tsv data results/profiles 4
python -I scripts/scan.py data/_listing/full_set.tsv data results/profiles/asgard_x2.hmm data/scan/asgard 4
python -I scripts/scan.py data/_listing/full_set.tsv data results/profiles/asgard_ord_x2.hmm data/scan/asgard_ord 4
python -I scripts/scan.py data/_listing/full_set.tsv data results/profiles/rfam_x2.hmm data/scan/rfam 4
python -I scripts/classify.py data/_listing/scan_set.tsv data/scan/asgard results/calls data/_listing/named_genomes.tsv
python -I scripts/classify.py data/_listing/scan_set.tsv data/scan/asgard_ord results/calls data/_listing/named_genomes.tsv
python -I scripts/classify.py data/_listing/scan_set.tsv data/scan/rfam results/calls data/_listing/named_genomes.tsv
python -I scripts/planted.py data/_listing/full_set.tsv data data/scan/asgard results/profiles/asgard_x2.hmm results/planted.tsv 4
python -I scripts/planted.py data/_listing/full_set.tsv data data/scan/asgard results/profiles/asgard_x2.hmm results/planted_draw1.tsv 4 draw=1
python -I scripts/survey_stats.py results/calls results asgard results/planted.tsv results/planted_draw1.tsv
```

The RNA runs (findings 9–13). Each stream checks the md5 of both files of
the run and stops with an error if one does not match:

```
python -I scripts/stream_filter.py DRR620298 data/_listing/rna_runs.tsv data/_listing/rna_targets.tsv data data/rna
python -I scripts/stream_filter.py DRR620299 data/_listing/rna_runs.tsv data/_listing/rna_targets.tsv data data/rna
python -I scripts/junctions.py data/rna/DRR620298.kept.fastq.gz data/_listing/rna_targets.tsv data data/rna/DRR620298 4
python -I scripts/junctions.py data/rna/DRR620299.kept.fastq.gz data/_listing/rna_targets.tsv data data/rna/DRR620299 4
python -I scripts/junction_stats.py data/rna data/_listing/rna_targets.tsv results/profiles/asgard_x2.hmm results
python -I scripts/junction_in_genome.py results/rna_circles.tsv data/_listing/culture_genomes.tsv data results/rna_junction_in_genome.tsv
```

The second program (findings 8 and 13) and the check of the numbers quoted
above:

```
python -I scripts/recount.py genomes data/_listing/full_set.tsv data results/profiles/asgard.hmm results/recount_genomes_calls.tsv 4
python -I scripts/recount.py junctions data/rna/DRR620298.kept.fastq.gz data/_listing/rna_targets.tsv data data/rna/DRR620298.recount.tsv
python -I scripts/recount.py junctions data/rna/DRR620299.kept.fastq.gz data/_listing/rna_targets.tsv data data/rna/DRR620299.recount.tsv
python -I scripts/compare_recount.py results/calls/asgard.genomes.tsv results/recount_genomes_calls.tsv data/_listing/rna_targets.tsv data/rna results data
python -I scripts/check_readme.py
```

`-I` runs Python in isolated mode, so that nothing in the download folder can
be picked up as code.

## Files

- `data/_listing/named_genomes.tsv` — the 18 genomes the page names (made by
  hand from the page).
- `data/_listing/scan_set.tsv`, `full_set.tsv`, `small_set.tsv` — the genome
  lists, written by `build_listing.py` with a fixed seed: the 4,259 genomes
  of the search, the same plus the 3 culture genomes that are not in GTDB's
  species list, and a subset of 98 used to try the method first.
- `data/_listing/fetch_log_*.tsv` — every genome downloaded, with the md5 of
  its sequence file.
- `data/_listing/culture_genomes.tsv` — the three culture genomes, fetched
  with their annotation.
- `data/_listing/rna_runs.tsv` — the four files of the two RNA runs, with
  size and md5 (made by hand from the European Nucleotide Archive's file
  report).
- `data/_listing/srp_candidates.tsv` — the two candidate SRP RNA regions
  (made by hand, see Limitations).
- `data/_listing/rna_targets.tsv` — the 12 regions whose reads are kept,
  written by `rna_targets.py`. It was made from the search of the 98-genome
  subset. Made again from the final search it has the same 12 regions with
  gene ends up to 2 letters different; the file here is the one all RNA
  numbers come from.
- `scripts/fives.py` — the profile search and the permuted/ordinary rule.
  `build_profile.py`, `scan.py`, `classify.py`, `survey_stats.py` — profiles,
  search, calls under every reading, tables. `planted.py` — the planted-gene
  control.
- `scripts/stream_filter.py`, `rna_targets.py`, `junctions.py`,
  `junction_stats.py`, `junction_in_genome.py` — the RNA part.
- `scripts/recount_spec.md`, `recount.py`, `test_recount.py` — the second
  program and the description it was written from. `compare_recount.py`
  compares the two.
- `scripts/test_cc143.py` (with `scripts/test_data/`) — 80 unit tests.
  `check_readme.py` — recomputes the numbers in this README.
- `results/profiles/` — the profiles used, single and duplicated (`_x2`),
  with the aligned genes they were built from and Rfam's structure line.
  The `round1` files are the first of the two building rounds.
- `results/calls/<profile>.genomes.tsv` — one row per genome: its call
  under every reading, with GTDB's quality figures. `.loci.tsv` — every 5S
  hit with its positions, score, flags and sequence. `.summary.tsv` — counts.
- `results/survey_*.tsv` — the tables behind findings 1–6;
  `planted*.tsv` — finding 7; `recount_*.tsv` — findings 8 and 13.
- `results/rna_*.tsv` — the tables behind findings 9–12, one row per run and
  RNA.

## Method notes

**Profiles.** `rfam`: the 712 sequences of Rfam's RF00001 seed alignment,
consensus columns only (120 positions). `asgard` (main): the Asgard genomes
are searched with the duplicated `rfam` profile; near-complete genes (at
least 100 positions, E ≤ 0.001) are collected, permuted ones are put back in
ordinary order by their own alignment, and a new profile is built; this is
done twice (209 genes after the first round, 301 distinct genes after the
second). `asgard_ord`: the same, but no hit that crosses the middle is ever
used (32 genes, then 88). Profiles are built and searched with pyhmmer
(HMMER's `nhmmer`), one genome at a time, both strands, so the E-value is
relative to the genome.

**The call.** A hit with E ≤ 0.05 is a 5S gene found. For each hit the
profile positions that have a gene letter lined up with them are counted:
`a` in the first copy, `b` among the first 19 positions of the second copy.
The page's rule is at least 25 bits, `a` ≥ 40 and `b` ≥ 8. Added here:
(1) pieces of one gene reported as two hits are joined if they are on the
same strand, at most 60 letters apart, in profile order, and together cover
no more than one gene; (2) the tandem guard of finding 2: not permuted if at
least 8 of the first 19 positions of the first copy are also covered, or if
the second-copy part repeats at least 80% of the first-copy part; (3) a flag
for hits within 10 letters of a contig end or of a run of unknown letters.
A genome is "permuted" if any hit is, "both" if it also has another 5S hit.

**Planted control.** For each genome the best-scoring near-complete
ordinary gene is taken, cut at the letter lined up with the chosen profile
position, the parts swapped, and the result inserted at a random place at
least 500 letters from any 5S hit; all constructs of a genome go into one
copy of it, at least 1,500 letters apart. The whole genome is searched
again and the hit over each planted piece is called as above.

**RNA reads.** The two runs are read from the European Nucleotide Archive as a
stream. The connection broke and was picked up again 61 times in the HC1 run
and 174 times in the SC1 run, and once the HC1 stream delivered damaged data,
after which the program went back to its last checkpoint. At the end the md5
of each whole file and the number of read pairs matched the archive's
(`results/rna_run_counts.tsv`). A read pair is kept if either read shares 20
letters with a target region (tested at every 10th position, so any exact
match of 29 letters is found). Each kept read is laid on the RNA's strand of
the region as a chain of exactly matching stretches (12 letters to start one;
a mismatch is read through if 8 letters match after it). A read whose next
stretch lies upstream of the last is a back-jump, named by the position after
its last letter and the position where it goes on, moved left as far as the
letters allow. For a permuted gene the circle is the most common back-jump
from within 15 letters of the gene's end to within 15 of its start. The second
read of a pair, in the RNA's direction, is a sense read (in every region with
more than 100 reads, at least 99.4% of the second reads lie that way).

**The three-site test.** For each sense read with at least 25 letters inside a
circle: does it cross the junction, the GAA bulge (the gene letter lined up
with profile position 50, or the next one) and the closing loop (the first
letter of the ordinary 5S start), each with at least 12 letters on both sides.
The page's cutoffs are applied as written: the lowest of the three counts at
least one quarter of the highest, and at most one fifth of the reads starting
within 2 letters of the closing loop's 3′ side.

**Controls.** For an ordinary RNA, the sense reads that reach within 15
letters of its 3′ end are counted, and of them those that jump to within 15
letters of its own start. The ends are taken twice: as annotated, and as the
reads show them (the stretch covered at one tenth of the highest depth or
more). The two 5S genes of the methanogen are identical, so their reads
cannot be told apart and are counted together.

**Second program.** Written by a separate AI session that was given
`scripts/recount_spec.md` and nothing else of this folder. For genomes it
searches with the single `asgard` profile; where a hit covers only part of a
gene it takes the letters that follow it (or come before it), puts them on
the other side and searches the rearranged stretch. The page's thresholds
(25 bits, 40 positions, 8 of the first 19) are applied to that one
alignment, with the program's own guard against two genes in a row. For
reads it does no alignment: it looks for the 30-letter word made of the last
15 letters of a gene's circle and the first 15 of the same or the other
gene.

The analyses were scripted with AI assistance (Claude Code).

Author: Daniel Veljjanoski.
