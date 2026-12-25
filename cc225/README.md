# Independent re-run of Claude Conjecture #225

An independent computational check of one entry in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog:

> [#225](https://conjectures.claude.com/genome-gazing/225) — Resolvases,
> known for separating fused DNA circles, may also assemble gene cassette
> arrays in flavobacteria

This repository is not affiliated with Anthropic. It re-runs the page's
genome analyses with code written from the page's description, not from the
page's programs. My background is software engineering, not biology: the
counts are reproducible, and the biological interpretation is left to
specialists.

**In short.** Most shares that were re-run come out close to the page's. The
totals are larger: my genome list is larger and holds many extra genomes of
the five genera that have the arrays. Some cassette figures differ (finding
7), and several analyses were not re-run. Whether the resolvases build the
arrays is a question for an experiment, and nothing here tests it.

- **Arrays.** The page's repeat forms 1,375 arrays in 732 of 6,244 genomes
  (the page: 881 arrays in 469 of 5,463). The genome lists differ, because
  the page's list is not published. With one genome per species the two
  agree closely: 293 of 4,674 genomes have arrays here, 282 of 4,065 on the
  page. All 14 genomes
  the page names have arrays.
- **Position.** Within 8,000 letters of the small serine recombinase genes
  of the four groups found before arrays, 1,101 repeats lie after the gene on
  its strand and 26 elsewhere (97.7%; the page: 615 and 16, 97.5%).
- **How much of that is built in.** The page says part of this bias is built
  in, because the groups were chosen by lying before arrays. Two counts that
  choose no group still show it. Pooled over every intact small serine
  recombinase gene with complete flanks, the split is 1,151 against 88
  (92.9%; random genes: 29.0%); 1,101 of those 1,151 repeats are at the four
  groups. And of 712 arrays with enough sequence at both ends, an intact
  gene of this kind, of any group, lies only before the first repeat at 171
  and only after the last repeat at 1 (539 have none at either end). Outside the four groups there is much less
  bias: with one genome per species, 19 against 38 together (the page's
  nearest control: 12 against 23), though a few small groups show it.
- **Most arrays have no gene of the four groups before them.** 661 of 863
  arrays with enough sequence before them have no intact gene of the four
  groups within 10,000 letters (76.6%; the page: 476 of 618, 77.0%).
- **Half-site.** A look-alike of the group's own repeat lies 60 to 200 letters
  before the gene, on the opposite strand, at 228 of 262 loci of the two
  marine groups (87.0%; the other variant: 0.4%; the page: 88% and 2%). In
  the main *Chryseobacterium* group it is 151 of 167 (90.4%; the other
  variant: 1.8%). The second *Chryseobacterium* group has none with three
  mismatches allowed (0 of 50).
- **Cassette copies.** Copies of a cassette that sit beside different
  neighbours are 33.9% identical in the 10 letters before the repeat and
  86.2% in the 7 letters after it (the page: 33–35% and 85–87%), in 433
  families (the page: 315). This is for marine repeats in arrays; for all
  marine repeats it is 37.3% and 84.6%. At look-alike places that are not
  repeats the same rule finds 20 families and no step. One count differs
  clearly from the page: for both variants with one genome per species I get
  44.1% and 81.4%, the page 27% and 66–75%.
- **Not re-run.** The page's section on raw sequencing reads, and several
  smaller analyses (see "Not re-run").

The data overlap with the page's: the same public genome collection (GTDB
release 232) and NCBI assemblies of the same genera. So this is a re-analysis
with independent code, not a replication on new data.

## Terms

- **Repeat**: one of the page's five 16-letter DNA sequences, with at most
  two letters changed, followed by the letters AT. Three of the five are the
  **marine variant**, two the ***Chryseobacterium* variant**.
- **Array**: three or more repeats on the same strand, each starting at most
  4,000 letters after the one before.
- **Cassette**: the DNA between one repeat and the next in an array, usually
  a gene or two.
- **Small serine recombinase**: a small enzyme that cuts and rejoins DNA at a
  site it recognises. **Resolvases** are one kind. Found here by the Pfam
  profile "Resolvase" (PF00239). **Intact** means a full-length copy (see
  "Rules fixed here").
- **Group**: intact small serine recombinase proteins that are at least 62%
  identical to a common member. The page calls its groups "clades".
- **After the gene, on its strand**: past the gene's end in the direction
  the gene is read, with the repeat written on the same strand as the gene.
  The page's "downstream on the same strand".
- **Half-site**: the page predicts that the enzyme cuts DNA at a site just
  before its own gene, and that the repeat resembles half of that site. Here:
  a look-alike of the repeat found just before the gene.
- **GTDB species representative**: the one genome that the GTDB database
  picks to stand for a species. "One genome per species" means these.
- **Locus**: one gene copy in one genome, with the DNA around it.

## What the page does not publish

The page gives its method in words. It does not publish:

- **the genome list.** It says "GTDB release 232 representatives and further
  NCBI assemblies of the same genera" and names 14 assemblies;
- **the resolvase groups.** It names no protein, no sequence and no rule for
  the three "clades", the two "control clades" or the "sister clade", and
  says only that intact enzymes "were recognized by one catalytic motif";
- **its programs**, or any table of repeats, arrays, loci or cassette pairs.

So every count here rests on rules I had to choose. They were fixed before the
full run and are listed next. The counts under other choices are given with
each finding.

### Rules fixed here

| Step | The page | Rule here |
|---|---|---|
| Genomes | GTDB r232 representatives and further NCBI assemblies of the same genera (5,463) | 4,674 GTDB r232 species representatives of the order Flavobacteriales; 845 other GTDB genomes of *Flagellimonas*, *Maribacter*, *Aquimarina*, *Croceitalea* and *Chryseobacterium*; 725 NCBI assemblies of those genera that are not in GTDB (6,244) |
| Repeat | any of five 16-letter sequences, at most two mismatches, followed by AT | the same; overlapping matches: the one with fewer mismatches is kept |
| Array | same-strand repeats up to 4 kb apart, three or more | the same, measured from start to start |
| Small serine recombinase | "one catalytic motif" | Pfam PF00239, score 23.3 or more, and no large-recombinase domain (PF07508, PF13408) |
| Intact | not stated | 150 to 300 amino acids, the profile matched from position 15 or earlier to 130 or later, not cut by a contig end |
| Groups | DIAMOND, 62% identity | MMseqs2, 62% identity over 80% of both proteins |
| Groups linked to arrays | "far outranked every other protein family" within 10 kb upstream of arrays | a group whose genes are the nearest intact one within 10 kb before the first repeat of 5 or more arrays in 3 or more species |
| Loci with complete flanks | not stated | 8,000 letters or more of sequence on both sides of the gene |
| Marine or *Chryseobacterium* group | not stated | by the family most of its members are in: Flavobacteriaceae or Weeksellaceae |

Genes were predicted with pyrodigal on every genome, so that all genomes are
treated alike.

## Findings

**1. The arrays are there.**

| | Page | Re-run |
|---|---|---|
| Genomes searched | 5,463 | 6,244 |
| Arrays | 881 | 1,375 |
| Genomes with arrays | 469 | 732 |
| One genome per species: genomes with arrays | 282 of 4,065 | 293 of 4,674 |
| Page-named assemblies with an array | 14 | 14 of 14 |

The re-run searched both variants in every genome; the page looked for the
marine variant in 2,465 genomes and the *Chryseobacterium* variant in 2,998.
Of the 1,375 arrays, 1,074 are made of the marine variant only, 261 of the
*Chryseobacterium* variant only, and 40 of both. 1,109 arrays are in the
family Flavobacteriaceae, nearly all of the marine variant, and 266 in
Weeksellaceae, nearly all of the *Chryseobacterium* variant.
By genus, counting GTDB's split genera with their parent:

| Genus | Genomes | With arrays |
|---|---|---|
| *Flagellimonas* | 450 | 250 |
| *Maribacter* | 385 | 117 |
| *Aquimarina* | 214 | 107 |
| *Croceitalea* | 56 | 15 |
| *Chryseobacterium* | 1,040 | 161 |
| all other genera | 4,099 | 82 |

Most single matches are not in arrays: 49,875 repeats were called, 8,073 of
them in arrays. The other 41,802 are probably mostly chance look-alikes
(36,600 have two mismatches; a genome has 6 of them at the median). Arrays are not chance:
when every repeat is moved to a random place in its own genome, 100 times,
4.2 arrays form on average (at most 10), against 1,375 observed.

The same count under other rules:

| Rule | Arrays | Genomes with arrays |
|---|---|---|
| the page's rule (main) | 1,375 | 732 |
| at most 1 mismatch | 987 | 579 |
| exact match only | 417 | 288 |
| at most 3 mismatches | 2,898 | 1,736 |
| AT not required | 2,106 | 1,203 |
| at most 2 kb apart | 1,314 | 675 |
| at most 8 kb apart | 1,364 | 756 |
| two or more repeats | 2,393 | 1,150 |
| four or more repeats | 941 | 574 |
| one variant per array | 1,369 | 726 |

The count is steady against the distance rule and moves a lot with the number
of mismatches and with the AT.

**2. Near the genes of the array-linked groups, almost all repeats lie after
the gene on its strand.** There are 2,246 intact small serine
recombinase genes, in 242 groups. Four groups pass the rule for "linked to
arrays": two marine (162 and 122 genes) and two in *Chryseobacterium* (169
and 51 genes). The page has three clades: one marine, one in
*Chryseobacterium*, and a smaller third.

Repeats within 8,000 letters of the gene, at loci with complete flanks:

| Loci | Number of loci | After the gene, same strand | Elsewhere | Share |
|---|---|---|---|---|
| Page: three clades | 206 | 615 | 16 | 97.5% |
| Re-run: four groups | 336 | 1,101 | 26 | 97.7% |
| – marine groups | 173 | 707 | 4 | 99.4% |
| – *Chryseobacterium* groups | 163 | 394 | 22 | 94.7% |
| – one genome per species | 157 | 494 | 16 | 96.9% |

"Elsewhere" is three positions together: after the gene on the other strand,
and before the gene on either strand. Under other choices:

| Choice | Groups | After, same strand | Elsewhere |
|---|---|---|---|
| groups at 40% identity | 3 | 1,133 | 41 |
| groups at 50% identity | 4 | 1,119 | 26 |
| groups at 80% identity | 8 | 1,080 | 25 |
| 3 arrays in 2 species | 4 | 1,101 | 26 |
| 10 arrays in 5 species | 4 | 1,101 | 26 |
| without the 127 assemblies NCBI flags as atypical | 4 | 1,097 | 26 |

**3. The bias is still there when no group is chosen.** The groups in
finding 2 were chosen because arrays lie after their genes, so a count of
repeats after their genes must come out high. The page says so. These
counts were designed to show what is there when no group is chosen, and what
the groups that were not chosen look like:

| Count | After, same strand | Elsewhere | Share |
|---|---|---|---|
| All intact small serine recombinase genes, no group chosen (1,455 loci) | 1,151 | 88 | 92.9% |
| – one genome per species (947 loci) | 513 | 54 | 90.5% |
| Such genes outside the four groups (1,119 loci) | 50 | 62 | 44.6% |
| – one genome per species (790 loci) | 19 | 38 | 33.3% |
| Page: such genes outside its three clades and a sister clade, one genome per species | 12 | 23 | 34.3% |
| Page: two control clades (181 loci) | 5 | 6 | 45.5% |
| Random genes, 20 per genome (80,821 loci) | 882 | 2,158 | 29.0% |
| Groups chosen without one genus, counted in that genus (176 loci) | 724 | 5 | 99.3% |

Of the 1,151 repeats in the first row, 1,101 are at the four groups, so the
pooled count says the bias is there before any choosing, not that it is
everywhere. The random genes give the baseline. Outside the four groups
there is little bias taken together, but a few small groups show it: three
of them, each before two arrays or none, have five or more repeats and all
of them after the gene on its strand (18, 7 and 5 repeats). The page's control in the fifth row also leaves out a
"small marine sister clade", which this re-run does not define, so the two
are not like for like.

A second count uses no gene groups at all, and counts arrays, not repeats.
For each array with 10,000 letters of sequence on both sides, is there an
intact small serine recombinase gene before the first repeat, or after the
last one?

| | All genomes | One genome per species |
|---|---|---|
| Arrays with 10,000 letters on both sides | 712 | 323 |
| Gene before the first repeat only | 171 | 82 |
| Gene after the last repeat only | 1 | 1 |
| Both | 1 | 1 |
| Neither | 539 | 239 |

All 172 arrays with such a gene before them have one on the array's strand.

Two notes on these controls. The count "without one genus" covers the marine
groups almost alone: with *Chryseobacterium* left out, its two groups are no
longer chosen, because nearly all their arrays are in that genus. And a
split of the species into two random halves (choose in one half, count in
the other) taught nothing: 199 of 200 splits chose the same four groups in
both halves, so the count hardly moved (97.6%).

**4. Most arrays have no such gene before them.** Arrays with at least
10,000 letters of sequence before the first repeat:

| | Page | Re-run | Re-run, one genome per species |
|---|---|---|---|
| Arrays assessed | 618 | 863 | 390 |
| No intact gene of the array-linked groups within 10,000 letters before | 476 (77.0%) | 661 (76.6%) | 295 (75.6%) |
| No intact small serine recombinase gene of any group | – | 657 (76.1%) | 293 (75.1%) |
| An intact gene of the array-linked groups before | 142 | 202 | 95 |

The page words this two ways: arrays that "lack an intact resolvase gene"
and that "lacked an intact gene for these resolvases". The first row takes
the second wording. With broken, partial and large copies counted too, 269
of the 863 arrays have a serine recombinase gene before them.

**5. Genomes with these genes more often have arrays.** A genome with a gene
of the four groups has an array in 323 of 431 cases (74.9%); a genome without
one in 409 of 5,813 (7.0%). With one genome per species: 132 of 173 (76.3%)
against 161 of 4,501 (3.6%). This count is partly circular, like finding 2:
the groups were chosen by their arrays. With any intact small serine
recombinase gene and no group chosen it is 400 of 1,597 (25.0%) against 332
of 4,647 (7.1%). The page gives no numbers for this and used only genomes
over 95% complete; that filter was not applied here.

**6. A look-alike of the group's own repeat lies before the gene, in the
two marine groups and the main *Chryseobacterium* group.** As on the page:
the opposite strand is searched 60 to 200 letters before each intact gene,
with at most three mismatches. A gene needs only 400 letters of sequence
before it to be counted here, so there are more loci than in finding 2,
which needs 8,000 on both sides.

| Group | Loci | Own variant | Other variant |
|---|---|---|---|
| Page: marine clade | 133 | 88% | 2% |
| Page: *Chryseobacterium* clade | 120 | 88% | 2% |
| Re-run: both marine groups | 262 | 228 (87.0%) | 1 (0.4%) |
| – marine group 1 | 149 | 126 (84.6%) | 0 |
| – marine group 2 | 113 | 102 (90.3%) | 1 |
| – one genome per species | 119 | 98 (82.4%) | 1 (0.8%) |
| Re-run: main *Chryseobacterium* group | 167 | 151 (90.4%) | 3 (1.8%) |
| Re-run: second *Chryseobacterium* group | 50 | 0 | 0 |
| Re-run: both *Chryseobacterium* groups | 217 | 151 (69.6%) | 3 (1.4%) |

Controls, same search:

| Control | Loci | Marine variant | *Chryseobacterium* variant |
|---|---|---|---|
| Same loci, same strand as the gene (wrong strand) – marine groups | 262 | 27 (10.3%) | 0 |
| Same loci, wrong strand – *Chryseobacterium* groups | 217 | 4 (1.8%) | 11 (5.1%) |
| Other intact small serine recombinase genes, Flavobacteriaceae | 964 | 21 (2.2%) | 15 (1.6%) |
| Other intact small serine recombinase genes, Weeksellaceae | 665 | 43 (6.5%) | 24 (3.6%) |
| Random genes, Flavobacteriaceae | 82,539 | 530 (0.6%) | 598 (0.7%) |
| Random genes, Weeksellaceae | 24,267 | 163 (0.7%) | 193 (0.8%) |

Four things the table does not show:

- The match lies in a narrow range: 67 to 103 letters before the gene in
  the marine groups (median 89), 66 to 122 in the main *Chryseobacterium*
  group (median 109).
- With one exception the matches are not repeats. A repeat ends in AT. The
  228 marine matches are followed by GT (197), AC (25) or GC (6), never by
  AT. Of the 151 *Chryseobacterium* matches, 143 are followed by AC and 1 by
  AT; that one is the only match that is also a called repeat.
- The second *Chryseobacterium* group has no match with up to three
  mismatches. With four allowed, 3 of 50 loci match its own variant and 7 of
  50 the marine one, so it shows no preference for its own. It may be the
  page's "smaller third clade" (29 loci on the page), for which the page
  allowed four mismatches and gives no result.
- One group that is not linked to arrays also has a look-alike: 32 of the 39
  loci of a Weeksellaceae group match the *marine* variant. Its genomes have
  no array before these genes. That is most of the 43 matches in the
  Weeksellaceae control row.

**7. Copies of a cassette differ before the repeat and match after it.** This
follows the page's third program. Two repeats in different genomes make a
pair if the sequence 101 to 300 letters after them is alike (30 or more
identical 15-letter stretches at matching positions) and the sequence 101 to
300 letters before them shares no identical 12-letter stretch. Nothing
nearer than 100 letters is used to pick pairs. One pair is taken per family
of matching sequences, and identity is counted in the 10 letters before the
repeat and the 7 letters after its AT. Values are means over 20 random
choices of the pair, with the range in brackets.

| Repeats used | Families (page) | Families | Before the repeat (page) | Before | After the AT (page) | After |
|---|---|---|---|---|---|---|
| Marine, in arrays, no other repeat within 320 letters after | 315 | 433 | 33–35% | 33.9% (33.1–34.8) | 85–87% | 86.2% (85.6–87.0) |
| Marine, all | 500 | 733 | 33–35% | 37.3% (36.8–37.9) | 85–87% | 84.6% (83.4–85.1) |
| Both variants, one genome per species | about 150 | 444 | 27% | 44.1% (43.4–45.0) | 66–75% | 81.4% (80.7–82.3) |
| Marine, one genome per species | – | 323 | – | 39.2% | – | 82.3% |
| *Chryseobacterium*, all | – | 271 | – | 48.4% | – | 82.9% |

Unrelated repeats give 31.8% and 32.1% in the first row's two windows (the
page: 31–33%). In 25.6% of pairs (marine, all) fewer than six of the seven
letters after the AT match; the page says "about a quarter of families".
Identity is 40.4% at the last letter before the repeat and 85.0% at the
first letter after the AT. The repeat lies between them, and its letters
are alike in any pair, because every place compared is a repeat.

The "Marine, all" row is just outside the page's ranges on both sides
(37.3% and 84.6%). The "both variants, one genome per species" row does not
agree with the page: the page reports a weaker match after the AT (66–75%)
and a lower one before (27%). The numbers of families differ too (444
against about 150), so the pairs were probably not picked the same way. The
page's rule for that count is not given.

Controls:

| Control | Families | Before | After |
|---|---|---|---|
| Sides swapped: alike before, different after | 743 | 83.6% | 38.6% |
| Look-alike places far from any repeat, same rule | 20 | 64.5% | 70.4% |
| Look-alike places, sides swapped | 24 | 70.9% | 71.7% |

The rule for picking pairs forces the sequence to change from "different" to
"alike" somewhere within 200 letters, so some step is built in. The
look-alike control shows what the rule does where there is no repeat: it
finds few pairs (20 families from 21,345 places, against 733 from 21,398
repeats) and no step at the place. With the sides swapped the step is as
sharp, in the other direction. So among pairs picked this way, the change
between "different" and "alike" falls at the repeat itself, whichever side
is the shared one. The count does not show how that came about. The page
names gene loss as one other explanation.

**8. The two long arrays share three cassettes in a different order, under a
rule I loosened after looking.** The page says the two longest arrays linked
to a resolvase gene (in GCF_042140175.1 and GCF_965228305.1) "share three
single-copy cassettes in a different order". My first rule for "the same
cassette" (half of all 15-letter stretches shared) found two. A looser rule
(40% of 11-letter stretches, lengths within 20%), chosen after seeing that,
finds
three, in positions 10, 11 and 25 of one array and 24, 1 and 12 of the
other (and a fourth cassette shared with another array of the second
genome). This is a description that agrees with the page, not a test. With
the same rule, GCF_017313105.1 and GCF_017313275.1 share three cassettes in
a different order, and GCA_947488005.1 and GCF_044596045.1 share none, as
the page says ("differ in cassette order", "carry different arrays"). In
this re-run both long arrays have 26 repeats; one array with such a gene
before it is longer (32 repeats, in GCA_947493175.1).

**9. Checks on the code.**

- *Second program.* A second program was written by an AI subagent from a
  prose specification (`scripts/recount_spec.md`) without seeing the main
  code. It recounts repeats, arrays, the positions around the genes, the
  half-site and the cassette pairs. On all 6,244 genomes its 52 counts
  equal the main program's, and its per-genome counts match in all 6,244
  genomes (`results/full_recount_comparison.txt`). It takes the list of
  genes and groups from the main program, so it does not check gene finding
  or grouping.
- *Planted arrays.* Made-up arrays of 3, 5 and 8 repeats were written into
  12 real genomes, with five kinds of decoy (three changed letters; no AT;
  more than 4,000 letters apart; alternating strands; two repeats only). All
  36 planted arrays were called exactly, no decoy was called as an array,
  and no call was gained or lost elsewhere.
- *Unit tests.* 28 tests on small made-up sequences.
- *Code review.* A reviewer that had not seen my results read the code
  before the full run. Its findings were fixed first; the main ones were
  species names leaking across the two halves of the split in finding 3,
  and a look-alike control that was larger than the set it was compared to.
- `scripts/check_readme.py` recomputes the numbers in this README from the
  result tables.
- *Text review.* Two AI reviewers compared this README with the tables and
  the page text. Their findings, mostly rows that did not compare like with
  like and sentences that said more than a count can show, were fixed.

## Not re-run

- **Raw sequencing reads.** The page's fourth section (four pure cultures,
  about 4,000 reads with a repeat, one new junction; two sediment runs; 99
  runs from 85 strains; 79,600 reads from nine strains). Nothing of it was
  re-run.
- **How the repeat and the enzyme were found.** The screen for recurring
  12-letter sequences, the ranking of protein families before arrays, and
  the separate screen that ranked array repeats beside recombinase genes.
  The re-run starts from the page's five sequences and from the Pfam
  resolvase profile.
- **The page's two control clades.** They are not defined. Finding 3 uses
  all other intact small serine recombinase genes.
- **The page's first two cassette programs** (the 34% and 94–95% figures,
  "at least 170 marine cassettes"). Finding 7 follows the third program
  only, which the page itself calls the less selected count.
- **Presence and absence of segments** (24 genome pairs), the 86 pairs of
  resolvase genes with different upstream flanks, cassette sharing between
  species, repeat decay and the search for a second half-site in 4,065
  genomes, and the cassette gene annotation.
- **Genome completeness.** No completeness filter was applied.

## Limitations

- **Not independent data.** Same genome collection as the page. Agreement
  shows the counts can be recomputed, not that new data confirm them.
- **The genome list is mine.** It is larger than the page's (6,244 against
  5,463), so totals are not comparable one to one. Shares are easier to
  compare, though the genome lists and the groups still differ.
- **The groups are mine.** Four groups against the page's three clades, with
  MMseqs2 in place of DIAMOND and my own rule for "intact". The share changes
  little with the identity level (96.5% to 97.7%, finding 2); the number of
  loci counted changes more (325 to 544).
- **"Resolvase" is a loose label.** The Pfam profile also matches DNA
  invertases and other small serine recombinases, and the page says its
  *Chryseobacterium* clade is closest to invertases. This README says "small
  serine recombinase" for the genes it counts.
- **Related genomes are not independent.** 1,570 of the genomes are further
  genomes of five genera, many of the same species. Counts with one genome
  per species are given beside the totals. No correction for shared ancestry
  was made.
- **Chance look-alikes.** With two mismatches allowed, 41,802 repeats are
  called outside arrays. They add noise to findings 2, 3 and 7 and cannot be
  told apart from real single repeats.
- **NCBI names.** The 725 assemblies not in GTDB are placed by their NCBI
  genus name; their species are not used in the species split. 127 are
  flagged atypical by NCBI and are kept (finding 2 gives the count without
  them).
- **Gene calls are mine.** pyrodigal, not NCBI's annotation. A gene missed
  or cut by the gene finder is not counted.
- **Finding 7 is my reading of one paragraph.** How families are formed, how
  the pair is picked and how unrelated repeats are drawn are my choices.
- **Finding 8** was adjusted after looking, as it says.
- **No experiment.** Nothing here shows that a resolvase binds or cuts the
  repeat, or that cassettes move.

## Data and acknowledgment

The genomes are public assemblies downloaded from NCBI; they are not stored
in this repository. Taxonomy is from GTDB release 232, the protein profiles
from Pfam. The page carries this note, and it holds for this re-run too,
which uses the same assemblies: "Assembly GCF_965228305.1 and 17 further
genomes with arrays derive from ENA studies whose data are made available by
their depositors subject to the Tree of Life Open Data Release Policy, as do
other genomes among those searched."

## Reproduce

Python 3.12 with `pip install -r requirements.txt`, and
[MMseqs2](https://github.com/soedinglab/MMseqs2) (tested with release
20-ae60e). Run from the `cc225` folder. `data/` is not in the repository
except `data/_listing/`. Downloaded files are treated as untrusted, hence
`python -I`.

Unit tests (no data needed):

```
python -I -m unittest discover -s scripts -p "test_*.py"
```

The four Pfam profiles:

```
python -I scripts/fetch_pfam.py data
```

The genome list is already in `data/_listing/full_set.tsv`. To build it
again you need GTDB's `sp_clusters_r232.tsv` and
`bac120_taxonomy_r232.tsv.gz` (release 232 folder of
data.gtdb.ecogenomic.org) in `data/gtdb/`. The first command asks NCBI for
today's assemblies of the five genera, so its output changes over time; the
saved listing is from 25 December 2026.

```
python -I scripts/list_ncbi_assemblies.py data/_listing/ncbi_genera_new.tsv
python -I scripts/build_full_set.py data/gtdb/sp_clusters_r232.tsv data/gtdb/bac120_taxonomy_r232.tsv.gz data/_listing/ncbi_genera_2026-12-25.tsv data/_listing/full_set.tsv
```

Main analysis (6,244 genomes, 6 GB download, 1 GB of scan files; about two
and a half hours on 6 cores, most of it the download and the scan):

```
python -I scripts/fetch_genomes.py data/_listing/full_set.tsv data data/_listing/fetch_log_full.tsv
python -I scripts/scan_genomes.py data/_listing/full_set.tsv data workers=6
python -I scripts/collect.py data/_listing/full_set.tsv data results full workers=6
python -I scripts/census_summary.py results full
python -I scripts/clades.py results full PATH_TO_MMSEQS data/tmp_mmseqs
python -I scripts/cassette_pairs.py data results full
python -I scripts/planted_control.py results full data n=20
python -I scripts/two_arrays.py results full data GCF_042140175.1:GCF_965228305.1 GCF_017313105.1:GCF_017313275.1 GCA_947488005.1:GCF_044596045.1
python -I scripts/halfsite.py data results full
```

Second program and the checks:

```
python -I scripts/recount_independent.py data/_listing/full_set.tsv data results/full_ssr.tsv results/full_ssr_groups.tsv results full
python -I scripts/compare_recount.py results full
python -I scripts/check_readme.py
```

The same commands with `small_set.tsv`, `fetch_log_small.tsv` and the tag
`small` run the 54-genome trial set (60 MB) in a few minutes.
`scripts/build_small_set.py` re-creates the trial listing.

## Files

- `scripts/repeats.py` — repeats and arrays. `scripts/scan_genomes.py`,
  `collect.py` — repeats, genes and Pfam hits for each genome; the joined
  tables.
- `scripts/list_ncbi_assemblies.py`, `build_full_set.py`,
  `build_small_set.py`, `fetch_genomes.py`, `fetch_pfam.py` — the listings
  and the downloads.
- `scripts/census_summary.py` — finding 1. `scripts/clades.py` — findings 2
  to 5. `scripts/halfsite.py` — finding 6. `scripts/cassette_pairs.py` —
  finding 7. `scripts/two_arrays.py` — finding 8.
  `scripts/planted_control.py` — the planted arrays.
- `scripts/recount_spec.md`, `recount_independent.py`, `compare_recount.py`
  — the second program, its specification and the comparison.
- `scripts/test_repeats.py`, `test_analysis.py` — 28 unit tests.
  `scripts/check_readme.py` — recomputes the numbers in this README.
- `data/_listing/` — the genome listings with GTDB taxonomy, the NCBI
  listing they were built from, and the download logs with checksums.
- `results/full_*.tsv` — the result tables; `results/small_*.tsv` — the
  trial set; `results/*_recount_comparison.txt` — output of the comparison.

## Method notes

**Repeats.** Each of the five sequences is compared with every position of
both strands. A match with at most two mismatches whose next two letters are
AT is a repeat of 18 letters. Where two matches overlap, the one with fewer
mismatches is kept (5 were dropped in the whole set).

**Arrays.** Repeats on one strand of one contig, in order; a new array
starts when the next repeat begins more than 4,000 letters after the last.
Runs of three or more are arrays.

**Positions around a gene.** A repeat is counted if it lies wholly within
8,000 letters before the gene's start or after its end. Repeats that touch
the gene are not counted. A repeat near two genes is counted at both, so the
counts in findings 2 and 3 are of repeat and gene pairs.

**Before an array.** The 10,000 letters before the first repeat, read in the
array's direction. An array is assessed only if its contig has that much
sequence there.

**Random genes.** 20 genes per genome that have no resolvase match, picked
with a fixed seed.

**Half-site.** The 140 letters from 61 to 200 before the gene's start are
searched on the strand opposite to the gene for any sequence of the variant
with at most three mismatches. The AT is not required. Per gene the best
match is kept: fewest mismatches, then nearest the gene.

**Cassette pairs.** Repeats with 330 known letters on both sides. Places
with identical surroundings in several genomes are counted once. Families
are sets of repeats linked by the "alike after" rule. In each of 20 draws
one pair from different genomes that also passes the "different before" rule
is picked per family. Identity is letters equal over letters compared, with
no gaps. Unrelated repeats are random pairs from different families and
genomes. Look-alike places are matches of the marine sequences that are not
repeats (three mismatches, or no AT), at least 4,000 letters from any
repeat, as many per genome as it has usable marine repeats.
