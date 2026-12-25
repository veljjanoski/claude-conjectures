# Independent re-run of Claude Conjecture #231

An independent computational check of one entry in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog:

> [#231](https://conjectures.claude.com/genome-gazing/231) — A Y1 transposase
> may diversify cyanobacterial GUN4 sensor genes by triggering replacement of
> their 3′ ends

This repository is not affiliated with Anthropic. My background is software
engineering, not biology: the counts are reproducible, and the biological
interpretation is left to specialists.

**What was and was not re-run.** The page's idea is that an enzyme (the Y1
transposase) cuts the end of a neighbouring gene again and again, and that
the cell then swaps that end for a different one. **Counting genomes cannot
test that idea, and this re-run does not test it.** It can only check the
counts the page offers as support:

| The page's support | Re-run here? |
|---|---|
| Replacements of the gene end are more common beside an intact Y1 gene (species counts in 6,343 assemblies) | Yes, in full, with code written from the page's description and rules of my own where the page gives none |
| Motif copies rarely lie near a reverse transcriptase gene | Yes |
| A pyrimidine two letters before the junction of tandem duplications, in assemblies | In part, with my own definition of a duplication (finding 14) |
| Lake metagenome reads (*Sphaerospermopsis*, *Pseudanabaena*), culture reads, small changes in reads | No |
| The larger scan, the held-out test with 784 newer assemblies, the same-locus and matched tests, donor searches | No |

The genomes are, by count, the page's own set (the page gives no list), so
this is a re-analysis with independent code, not new evidence.

**In short.** (The terms are explained in the next section. Briefly: a
*replacement* is a place where two genomes of one species carry unrelated
letters between stretches that are nearly the same; *intact* means a whole
Y1 gene, a *remnant* a leftover piece of one; the *motif* is a 16-letter DNA
pattern the page gives.) The species counts are close to the page's. With
my rules, 9 of 51 species show a replacement beside an intact, facing Y1
gene (page: 8 of 48). Eight of the nine are in the eight genera the page names; the ninth
is *Microcystis aeruginosa_C*. With neither a Y1 gene nor the motif, 5 of
574 species show one (page: 1 of 560, or 3 of 560 with two cases it
excluded). Beside a Y1 remnant it is 0 of 15, and beside the motif alone 0
of 108 (page: 0 of 130 and 0 of 46; my "remnant" class is much smaller than
the page's, whose rule is not given). Fisher's exact test on 9 of 51
against 5 of 574 gives P = 1.2e-7. The share is higher beside intact Y1
under each of 25 other rule choices I tried (P from 3.4e-11 to 0.0068;
finding 9).

Four things a reader should know before leaning on that:

- **My rules were set on the page's own positive species.** Outside that
  trial set the counts are 1 of 43 beside intact Y1 against 4 of 567 with
  neither, which is no clear difference (P = 0.31). So this re-run shows
  that the page's eight species can be found again by an independent
  program, and that few other species show the same thing. It does not add
  new positive species beyond one.
- **The rows are not separate samples.** 50 of the 51 species with an
  intact-Y1 locus also have loci with neither, and are counted in both rows.
- **Many calls rest on metagenome genomes** (genomes pieced together from
  the mixed DNA of a sample), which can join a gene end to the wrong
  neighbours. With isolate genomes only, the counts are 3 of 27
  against 2 of 257 (P = 0.0068).
- **The largest "neither" case is the same locus as an intact-Y1 case.** In
  *Pseudanabaena sp020404895* one gene end carries a facing Y1 gene in some
  genomes and none in most, and is replaced in both groups (finding 8). The
  page describes a *Pseudanabaena* locus of this kind from reads; I cannot
  tell whether it is the same one.

Motif copies rarely lie near a reverse transcriptase gene, as on the page:
29 of 4,032 motif copies with at most one mismatch have such a gene within
2,000 letters, 40 within 10,000 (page: 29 of 4,778, with no distance given,
so only "rarely" can be compared). The duplication count from assemblies
points the same way as the page's: 26 of 33 exact tandem duplications at the
gene end have a pyrimidine (the letter C or T) two letters before the
junction (the place where the two copies meet), against 126 of 242 elsewhere
in the compared stretch (page: 28 of 33 against 9 of 24). As on the page,
the bias is also there at loci without Y1 (17 of 21).

Checks on my own code: a second program written from a prose description
alone agrees on all 4,780 gene ends of a 555-genome check set and on the
class and call of all 17,472 pairs both programs compare (finding 13); a
planted known-answer control; the same rule run at the ends of other genes
(3 of 657 species); 35 unit tests; a script that recomputes every number in
this file from the tables. The second program covers the gene ends, the
Y1 states, the pair classes and the replacement calls. The census, the
reverse transcriptase count and the duplication count have no second
implementation.

## The page against this re-run

| | Page | This re-run |
|---|---|---|
| Assemblies | 6,343 (GTDB R232, no list) | 6,343: every genome of GTDB class Cyanobacteriia, all downloaded. The same set by count; the page gives no list |
| GUN4-type gene ends | 27,622 | 28,562 (signature, stop codon and GUN4 profile); 30,964 with signature and stop codon alone |
| Species with a replacement beside intact Y1 | 8 of 48 | 9 of 51 |
| Genera of those species | *Nodularia*, *Pseudanabaena*, *Sphaerospermopsis*, *Limnospira*, *Leptolyngbya_A*, *Thermoleptolyngbya*, JAAFJU01, JBEAPM01 | the same eight, and *Microcystis* |
| The 16 assemblies the page links | | 14 take part in a replacement beside intact Y1; all 16 when the flanks are placed the other way |
| Beside a Y1 remnant | 0 of 130 | 0 of 15 |
| Beside the motif alone | 0 of 46 | 0 of 108 (at most two mismatches); 0 of 76 (at most one) |
| Neither Y1 nor remnant | 1 of 560; 3 of 560 with two excluded cases | 5 of 574 (two of them 30 letters or longer) |
| P, intact against neither | 7.2e-9; 1.2e-7 with the excluded cases | 1.2e-7 |
| Narrowed control | 0 of 114, P = 3.8e-5 | 2 of 185, P = 2.2e-5 |
| Pairs of haplotype sequences | 117 beside Y1, 8,061 without (what counts as "beside Y1" is not said) | 60 beside intact Y1, 31 beside a remnant, 4,390 with neither or the motif alone |
| Replacement beside intact Y1 without a complete motif | yes | yes: 6 of the 20 replaced haplotype pairs |
| Motif copies near a reverse transcriptase gene | 29 of 4,778 (no distance given) | 29 of 4,032 within 2,000 letters, 40 within 10,000 |
| Duplications with a pyrimidine two letters before the junction | 28 of 33 in or just before segments; 9 of 24 farther away | 26 of 33 at the gene end; 126 of 242 elsewhere |
| The same, without Y1 and beside intact Y1 | 10 of 11; 3 of 4 | 17 of 21; 5 of 7 |
| Larger scan, held-out test, reads | | not re-run |

## Terms

- **Cyanobacteria**: bacteria that live from sunlight, like plants. The page
  uses 6,343 genomes of them.
- **Genome assembly, contig**: a genome as put together from sequencing
  data. Most assemblies here are in pieces (contigs), not one chromosome. A
  gene near the end of a contig may be cut off.
- **GTDB**: the Genome Taxonomy Database, which sorts bacterial genomes into
  species. Release 232 is used, as on the page. A name such as
  `s__Nodularia spumigena` or `s__JAAFJU01 sp025351345` is a GTDB species;
  names made of letters and digits are placeholders for species nobody has
  described.
- **Isolate, metagenome, single cell**: three ways to get a genome. From
  bacteria grown in the lab (isolate); put together from the mixed DNA of a
  water or soil sample (metagenome); or from one cell picked out of a sample.
  A metagenome genome can mix pieces of several closely related strains.
- **Gene, protein, codon, reading frame, stop codon**: a gene is read three
  letters (one codon) at a time, each codon giving one building block (amino
  acid) of a protein. The reading frame is where the threes start. One of
  three stop codons ends the protein. The **3′ end** of a gene is its last
  part, the part read last.
- **Strand**: DNA has two strands that run in opposite directions. A gene
  lies on one of them. Two genes on opposite strands that point at each
  other are called "facing" here.
- **GUN4**: a family of proteins that help the cell control the making of
  chlorophyll. The page is about the last part of genes of this family, and
  calls them sensor genes.
- **Signature**: the 14-amino-acid pattern the page gives to pick these
  genes: `W-x3-[ST]-x3-[FY]-[GS]-[FYLIVW]-[STRKNG]-x-Q` (`x` is any amino
  acid, a bracket is a choice). A **GUN4-type gene end** here is a place
  where this pattern is read in a frame that goes on to a stop codon and
  that matches the GUN4 profile.
- **Segment**: the page's word for the last part of the gene, the part it
  says gets replaced. Here a replacement is looked for between the signature
  and the stop codon.
- **Transposase, Y1**: a transposase is the enzyme of a "jumping gene", a
  piece of DNA that can copy or move itself. The Y1 kind (family
  IS200/IS605) cuts one strand of the DNA.
- **Profile, bit score**: a profile is a statistical model of a protein
  family, built from many members. Pfam is the public collection of such
  profiles. A search gives each match a bit score; Pfam publishes a cut-off
  for each profile above which a match is trusted. Profiles used: PF01797
  (Y1 transposase), PF05419 (GUN4), PF00078 (reverse transcriptase).
- **Intact, cut, remnant, none**: my four states of the Y1 gene just after a
  GUN4-type gene end. *Intact*: a whole facing Y1 gene. *Cut*: the same, but
  the contig ends inside it. *Remnant*: only a weaker or partial match to
  the Y1 profile. *None*: no match. The exact rules are in
  [the method section](#differences-from-the-pages-method-and-limits).
- **Motif**: the 16-letter DNA pattern the page gives,
  `TTCCG[A/T]TACCTGGCAC`, searched with at most two mismatches.
- **Conserved tail**: a short DNA pattern I found at the very end of many of
  these genes, around the stop codon: `TCTYGC`, 2 to 5 letters, `AGACTTGT`
  (`Y` is C or T). It is my reading of the page's "conserved sequence that
  follows variable segments", which the page does not spell out.
- **Locus**: a place in a genome; here one GUN4-type gene end with the DNA
  around it. **Haplotype**: one distinct version of that stretch of DNA.
  Many genomes of a species carry the same version; it is counted once.
- **Locus pair, haplotype pair**: a locus pair is two loci from two
  different genomes of one species. A haplotype pair is two different
  versions of the stretch. One haplotype pair can stand for many locus
  pairs, when many genomes carry each version. Two genomes with the same
  version make a locus pair but no haplotype pair.
- **Genus** (plural genera): a group of closely related species; the first
  word of a species name.
- **Six frames**: a stretch of DNA can be read in threes from three starting
  points on each of its two strands.
- **Local alignment**: a standard way to find the best-matching part of two
  sequences and score it.
- **Junction**: the place where the two copies of a duplication meet.
- **Inversion**: a stretch that sits in the DNA back to front, so that it
  reads the same from the other strand.
- **N**: the letter assemblies write where the sequence is unknown.
- **Post hoc**: decided after looking at the data.
- **Subagent**: a separate AI agent that was given a task of its own.
- **Flank**: the 600 letters on one side of a stretch.
- **Replacement**: the page's term. Two genomes of one species carry
  unrelated letters at the same place, between flanks that are nearly the
  same. How "unrelated" and "nearly the same" are measured here is in the
  method section.
- **Reverse transcriptase**: an enzyme that copies RNA into DNA. The page
  checks it to rule out a different known way of changing genes.
- **Tandem duplication**: a short stretch that appears twice in a row in one
  genome and once in another.
- **Pyrimidine**: the DNA letters C and T.
- **Fisher's exact test, P**: a standard test for a two-by-two table of
  counts. P is the chance of a table at least this uneven if the two rows
  did not differ.
- **Read**: one short piece of raw sequence from a sequencing run. The page
  also uses reads; this re-run does not.
- **Codes**: `GCA_…` and `GCF_…` name one genome assembly at NCBI, the public
  archive the genomes come from.

## Findings

Every number below comes from a table in `results/`; the file is named with
the finding.

### The genomes and the census

**1. The page's 6,343 assemblies are, by count, the GTDB class
Cyanobacteriia.** GTDB release 232 has exactly 6,343 genomes in that class,
in 2,402 species. All 6,343 were downloaded from NCBI and every file passed
NCBI's checksum. By NCBI's labels, 3,924 are from a metagenome, 433 from a
single cell and 1,986 from neither ("isolate" below). 803 species have two
or more genomes (4,744 genomes); only those can be compared.
(`data/_listing/cyano_all.tsv`, `ncbi_report.tsv`, `fetch_log.tsv`)

**2. 28,562 GUN4-type gene ends; the page has 27,622.** The signature is
read 32,017 times over the six frames. That is 31,428 gene ends when
matches before the same stop codon are joined. 464 of them run off their
contig before a stop codon, and 2,402 more do not match the GUN4 profile.
The remaining 28,562 lie in 6,061 of the 6,343 genomes. The page does not
say whether it also asked for a profile match; without one the count is
30,964. (`results/census.tsv`)

**3. Most "motif copies with two mismatches" are chance matches.** The
genomes hold 19,295 copies of the motif with at most two mismatches: 1,083
exact, 2,949 with one mismatch and 15,263 with two. The same search with
the motif's 16 letters in scrambled order (4 scrambled orders) finds 2 to
36 exact, 391 to 1,694 with one, and 10,213 to 30,953 with two. So copies
with two mismatches are no more common than chance, and part of those with
one mismatch are chance too. Only exact copies stand far above it.
The page counts 4,778 motif copies and says it allowed two mismatches; my
count with at most one mismatch is 4,032. (`results/census.tsv`,
`results/motif_chance.tsv`)

**4. An intact, facing Y1 gene follows 679 of the 28,562 gene ends.** 13
more are cut by a contig end, 240 have a remnant and 27,630 have none. The
679 lie in 575 genomes of 236 species; 122 of those species have two or
more genomes. A motif copy follows 2,165 gene ends: 528 of the 679 with
intact Y1 and 1,508 of those with none. The conserved tail is found at
7,509 gene ends, 5,759 of them with no Y1 and no motif.
(`results/census.tsv`, `results/locus_states.tsv`)

**5. Motif copies rarely lie near a reverse transcriptase gene.** Of the
4,032 copies with at most one mismatch, 29 have a match to the reverse
transcriptase profile within 2,000 letters, 35 within 5,000 and 40 within
10,000. Of all 19,295 copies, 273 have one within 10,000 letters. The page
gives 29 of 4,778 and does not say how near. (`results/census.tsv`)

### Replacements

**6. Replacements are seen in 9 of 51 species beside intact Y1 and in 5 of
574 with neither Y1 nor motif.** A species counts in a row when it has at
least one comparable pair of loci of that class.

| Y1 state of the pair | Species | With a replacement | Locus pairs | Replaced | Haplotype pairs | Replaced |
|---|---|---|---|---|---|---|
| Intact | 51 | 9 | 1,113 | 85 | 60 | 20 |
| Cut by a contig end | 1 | 0 | 1 | 0 | 0 | 0 |
| Remnant | 15 | 0 | 229 | 0 | 31 | 0 |
| Motif alone | 108 | 0 | 1,160 | 0 | 53 | 0 |
| Neither | 574 | 5 | 74,199 | 328 | 4,337 | 85 |
| Neither, with the conserved tail (part of the row above) | 185 | 2 | 21,745 | 303 | 590 | 78 |

576 of the 803 species with two or more genomes have a comparable pair in
some class. Fisher's exact test, two-sided, against the intact row:
neither, P = 1.2e-7; motif alone, P = 2.1e-5; neither with tail,
P = 2.2e-5; remnant, P = 0.11. The page's own counts give its P of 7.2e-9
with the same function, so the test itself is computed the same way.
The remnant row is too small to say anything: the page has 130 species
there and I have 15, possibly because its rule for a remnant, which is not
given, is wider than mine, which asks for a match to the Y1 protein
profile.

Two genomes that carry the very same version of a locus also count as a
comparable pair, one in which nothing was replaced. Many species are in the
table only through such pairs: with at least two different versions
required, the rows are 9 of 25 beside intact Y1 and 5 of 346 with neither
(finding 9). The page does not say how it treats identical copies. (`results/species_table.tsv`,
`results/species_calls.tsv`)

**7. The nine species beside intact Y1 are the page's eight genera and one
more.**

| Species | Genomes | Locus pairs | Replaced | Haplotype pairs | Replaced | Genomes in a replacement |
|---|---|---|---|---|---|---|
| *Nodularia spumigena* | 31 | 100 | 42 | 13 | 8 | 15 |
| *Sphaerospermopsis kisseleviana* | 21 | 66 | 19 | 6 | 3 | 8 |
| *Pseudanabaena sp020404895* | 51 | 16 | 8 | 6 | 3 | 5 |
| *Limnospira fusiformis* | 46 | 3 | 1 | 3 | 1 | 2 |
| *Leptolyngbya_A sp014695325* | 4 | 1 | 1 | 1 | 1 | 2 |
| *Thermoleptolyngbya sichuanensis* | 5 | 1 | 1 | 1 | 1 | 2 |
| *JAAFJU01 sp025351345* | 2 | 1 | 1 | 1 | 1 | 2 |
| *JBEAPM01 sp041164445* | 2 | 1 | 1 | 1 | 1 | 2 |
| *Microcystis aeruginosa_C* | 42 | 68 | 11 | 1 | 1 | 12 |

The replaced stretches are 15 to 119 letters long (the shorter of the two
sides), start 83 to 266 letters after the signature, and all but one end 27
to 58 letters before the end of the stop codon. Six of the nine species
rest on a single replaced pair of haplotypes. In 10 of the 20 replaced
haplotype pairs both genomes are isolates, all in *Nodularia*,
*Leptolyngbya_A* and *Thermoleptolyngbya*.

*Microcystis aeruginosa_C* is not among the page's genera. Its one replaced
pair of haplotypes (119 against 153 letters) lies in metagenome genomes, at
loci near a contig end; the call goes away when such loci are left out.

Of the 16 assemblies the page links, 14 take part in a replacement beside
intact Y1. The other two (GCF_028329245.1 and GCA_046315335.1) do so when
the flanks are placed at the signature and the stop codon instead of beside
the stretch; in their pairs a short insertion lies next to the stretch.
(`results/species_calls.tsv`, `results/replacement_calls.tsv`,
`results/page_named_genomes.tsv`)

**8. The five species with a replacement and neither Y1 nor motif, one by
one.** No locus in any of these calls has a similar second copy in its own
genome.

| Species | Letters (the two sides) | Genomes | What it is |
|---|---|---|---|
| *Pseudanabaena sp020404895* | 23 to 82 | metagenome | 77 replaced haplotype pairs, 30 genomes. The gene end (signature `WVHYSNGLYGLSVQ`) is the same one that has an intact Y1 gene in 6 genomes and is replaced there too; here Y1 is absent (in 37 genomes, 24 of them with the full 2,000 letters after the stop codon on the contig, so the gap is not a contig end). It keeps the conserved tail |
| *Microcoleus sp036705565* | 132 and 173 | isolates | One replaced haplotype pair, 3 genomes. No Y1 match within 10,000 letters on either side. Keeps the conserved tail |
| *Microcystis sp002282935* | 29 and 35 | metagenome | One haplotype (one genome) against five others. Lies 1,419 letters after the signature, in a much longer gene. Only just counts as unrelated (score 14, cut-off 14.5) |
| *Microcystis ichthyoblabe_A* | 12 and 12 | isolates | The shortest stretch the rule allows, 6 changes in 12 letters |
| *Hormoscilla sp014324065* | 16 and 16 | metagenome | The 16 letters are the same stretch read from the other strand (an inversion), not a replacement |

So two of the five are sizeable replacements (*Pseudanabaena*,
*Microcoleus*), and three are short or borderline. The page reports 1 of
560 and two more cases "excluded on inspection", without naming them. I
counted all five and did not exclude any.

Four of these five species also have loci of another class: *Pseudanabaena
sp020404895* and the two *Microcystis* species have loci beside intact Y1,
and *Microcoleus sp036705565* has loci with the motif alone.
(`results/replacement_calls.tsv`, `results/species_calls.tsv`)

**9. The gap holds under every other rule choice tried.** Species with a
replacement of species with a comparable pair. P is Fisher's exact test,
two-sided, intact against neither.

| Rule | Intact Y1 | Remnant | Motif alone | Neither | Neither, with tail | P |
|---|---|---|---|---|---|---|
| **Main rule** | 9 of 51 | 0 of 15 | 0 of 108 | 5 of 574 | 2 of 185 | 1.2e-7 |
| At least 20 letters | 9 of 51 | 0 of 15 | 0 of 108 | 3 of 574 | 2 of 185 | 1.5e-8 |
| At least 30 letters | 7 of 51 | 0 of 15 | 0 of 108 | 2 of 574 | 2 of 185 | 5.1e-7 |
| Unrelated: score under 0.35 of the length | 8 of 51 | 0 of 15 | 0 of 108 | 3 of 574 | 2 of 185 | 1.6e-7 |
| Unrelated: score under 0.65 of the length | 9 of 51 | 0 of 15 | 0 of 108 | 5 of 574 | 2 of 185 | 1.2e-7 |
| Flanks of 300 letters | 12 of 55 | 0 of 16 | 2 of 116 | 7 of 630 | 5 of 199 | 7.1e-10 |
| Flanks with no difference | 5 of 46 | 0 of 15 | 0 of 104 | 1 of 487 | 1 of 179 | 2.2e-5 |
| Flanks with up to 5 differences | 10 of 54 | 0 of 16 | 0 of 110 | 6 of 635 | 3 of 189 | 2.1e-8 |
| Flanks fixed at the signature and the stop codon | 12 of 51 | 0 of 15 | 0 of 108 | 4 of 574 | 2 of 185 | 3.4e-11 |
| Both flank placements at once | 9 of 51 | 0 of 15 | 0 of 108 | 3 of 574 | 2 of 185 | 1.5e-8 |
| An inserted or deleted run counts as one difference | 11 of 51 | 0 of 15 | 0 of 111 | 5 of 576 | 2 of 189 | 1.1e-9 |
| Y1 match covers at least 80 of 121 | 9 of 51 | 0 of 15 | 0 of 108 | 5 of 574 | 2 of 185 | 1.2e-7 |
| Y1 match covers at least 110 of 121 | 9 of 51 | 0 of 16 | 0 of 108 | 5 of 574 | 2 of 185 | 1.2e-7 |
| Y1 within 300 letters | 9 of 48 | 0 of 18 | 0 of 108 | 5 of 574 | 2 of 185 | 6.9e-8 |
| Y1 within 1,000 letters | 9 of 53 | 0 of 14 | 0 of 108 | 5 of 574 | 2 of 185 | 1.6e-7 |
| Y1 cut by a contig end counted as intact | 9 of 51 | 0 of 15 | 0 of 108 | 5 of 574 | 2 of 185 | 1.2e-7 |
| Remnant from 10 bits | 9 of 51 | 0 of 16 | 0 of 108 | 5 of 574 | 2 of 185 | 1.2e-7 |
| Both loci in the same Y1 state | 9 of 51 | 0 of 15 | 0 of 108 | 5 of 574 | 2 of 185 | 1.2e-7 |
| Motif with at most 1 mismatch | 9 of 51 | 0 of 15 | 0 of 76 | 5 of 574 | 2 of 200 | 1.2e-7 |
| Signature alone, no GUN4 profile | 9 of 51 | 0 of 15 | 0 of 108 | 5 of 582 | 2 of 185 | 1.0e-7 |
| No locus near a contig end (1,000 letters before, 2,000 after) | 7 of 48 | 0 of 13 | 0 of 97 | 5 of 549 | 2 of 168 | 8.2e-6 |
| No locus with a similar second copy in its genome | 9 of 51 | 0 of 14 | 0 of 108 | 5 of 573 | 2 of 185 | 1.2e-7 |
| Each species in one class only, the most complete | 9 of 51 | 0 of 13 | 0 of 88 | 1 of 424 | 0 of 86 | 8.9e-9 |
| Species needs two different haplotypes | 9 of 25 | 0 of 2 | 0 of 24 | 5 of 346 | 2 of 75 | 1.0e-8 |
| Isolate genomes only | 3 of 27 | 0 of 8 | 0 of 67 | 2 of 257 | 1 of 109 | 0.0068 |
| Inversion-like stretches not counted | 9 of 51 | 0 of 15 | 0 of 108 | 4 of 574 | 2 of 185 | 4.5e-8 |

What the rows show. Asking for 30 letters removes the two placeholder
genera from the intact row and leaves two species in the neither row.
Placing the flanks at fixed places adds three species beside intact Y1
(*Capilliphycus robustus*, *Pseudanabaena sp014696925*, *Umezakia
ovalisporum*). Flanks of 300 letters add three others (*Limnospira
platensis*, *Raphidiopsis raciborskii*, *Trichodesmium erythraeum*) and the
only two calls beside the motif alone. With each species in one class only,
the neither row keeps one call, the inversion. With isolate genomes only,
both rows shrink to a handful. (`results/species_table.tsv`,
`results/variant_species.tsv`)

**10. Outside the species the rules were set on, there is one call beside
intact Y1.** The trial set holds 19 species. Split by it:

| | Intact Y1 | Remnant | Motif alone | Neither |
|---|---|---|---|---|
| Trial set (rules set here) | 8 of 8 | 0 of 1 | 0 of 2 | 1 of 7 |
| All other species | 1 of 43 | 0 of 14 | 0 of 106 | 4 of 567 |

Outside the trial set, 1 of 43 against 4 of 567 is no clear difference
(P = 0.31). This does not contradict the page, whose eight species lie
inside the trial set, as far as I can tell (it names their genera, and
assemblies for six of them): it means my rules find the page's cases again
and almost no others. (`results/species_calls.tsv`, `data/_listing/small_set.tsv`)

### Controls

**11. At the ends of other genes the same rule calls 3 of 657 species.** As
a base rate, the scan also took the ends of other long reading frames (1 in
200, picked by a fixed hash; 58,338 gene ends) and ran the same comparison
and rule on them. 3 of 657 species have a call, with 5 replaced pairs of
haplotypes among 9,845. As a share of species that is the same order as
the neither row of the GUN4-type gene ends (5 of 574). As a share of
haplotype pairs it is not: 5 of 9,845 against 85 of 4,337 in the neither
row, 77 of which are the one *Pseudanabaena* gene end of finding 8. (`results/species_table.tsv`,
`results/control_calls.tsv`)

**12. Planted control: the rule finds made-up replacements of 15 letters
or more, and cannot tell two other things from a replacement.** On 400 real gene-end windows, in
three draws: a stretch swapped for random letters is called in 54 to 60%
of windows at 12 letters, 96 to 99% at 15, and at least 99% from 20 letters
up. Scattered single-letter changes, insertions, deletions, tandem
duplications, a run of N, a flank with three changes and a sequence cut
short are never called. Two look-alikes are called: an inversion of 50
letters (over 98%), and a 50-letter stretch in which 40% of the letters
were changed (52 to 54%; 18 to 20% at 30% changed; 1 to 2% at 20%). So
"unrelated" here cannot be told from "strongly diverged", and inversions
are flagged only by a separate test. (`results/control_planted_draw1.tsv`
to `draw3.tsv`)

**13. A second program, written from a prose description, agrees.** A
subagent that never saw the scripts wrote `second/second.py` from
`SPEC.md`. On the 176-genome trial set the two programs give the same
1,481 gene ends with the same Y1 state, motif and tail, and the same class
and call for the same 8,308 comparable pairs. On a 555-genome check set
made after the full run (all 13 species with a call, and 40 species drawn
with a fixed seed) they agree on all 4,780 gene ends and on class and call
for all 17,472 pairs both compare, 413 of them replacements. 25 more pairs
are comparable in one program only. All are at two gene ends where a
change sits exactly on the edge of a flank (a 7-letter insertion at its far
end; one letter right after the stop codon), which the description leaves
open. None is a replacement in either program, and the species counts of
the two programs are the same in every class. The second program covers
gene ends, pairs and calls only, not the census or the duplications. A code review by a subagent that was not
told what to expect, done before the full run, raised five points; all
were dealt with before any number given here. The one that changed counts:
two signature matches before one stop codon had been counted as two gene
ends. (`results/second_implementation.tsv`,
`results/second_implementation_trial.tsv`)

### Duplications

**14. Tandem duplications at the gene end: 26 of 33 have a pyrimidine two
letters before the junction.** This uses the stored comparisons of
assemblies, not reads. A duplication is counted when one haplotype has
extra letters that repeat the letters beside them exactly, and it cannot be
slid by a letter (so the junction is at one place). There are 275 of these
in 1,438 duplications of any kind. Positions are read on the strand
opposite to the GUN4 gene, where a facing Y1 gene lies.

| Where the junction lies | Duplications | Pyrimidine at −2 |
|---|---|---|
| Gene end (signature to stop codon) | 33 | 26 |
| Elsewhere in the compared stretch | 242 | 126 |
| Gene end, 3 letters or more | 23 | 21 |
| Elsewhere, 3 letters or more | 107 | 52 |
| Gene end, pair beside intact Y1 | 7 | 5 |
| Gene end, pair with no Y1 and no motif | 21 | 17 |

The share of pyrimidines over all compared sequence is 51.6%. Fisher's
exact test for 26 of 33 against 126 of 242 gives P = 0.0046. The 33 come
from 24 species in 13 genera. Two cautions. I looked at eight positions
around the junction, and −2 is the highest of them at the gene end, but +2
is close (24 of 33). And the bias is there without Y1 as well as beside
it; the page says of its own count that assemblies "showed the bias even at
loci without Y1". The page counts duplications within the segments or in
the 150 letters of the gene just before them; my gene end is everything
from the signature to the stop codon. (`results/duplication_summary.tsv`,
`results/duplications.tsv`)

## Not re-run

- **The idea itself.** Counting genomes cannot show that the transposase
  cuts the gene or causes the replacement. It can only show where
  replacements are seen. The page's own limitations say that Y1 "could
  merely mark loci that recombine readily rather than cause the
  replacements".
- **Everything that uses raw reads.** The lake metagenome reads
  (*Sphaerospermopsis* with 25 and 84 distinct segments, the reverse pattern
  in *Pseudanabaena*, 3 of 621 molecules), the culture runs, and the count
  of small changes that begin two letters after a pyrimidine (71% of 2,407
  against 53%; 31 of 32 tandem duplications). Finding 14 counts tandem
  duplications between assemblies instead, which is a different and much
  smaller data set.
- **The larger scan** (883 NCBI assemblies outside GTDB, 5,590 IMG/M
  assemblies, about 2,800 ENA assemblies, Logan contigs of 4,000 runs; 0 of
  51 beside a remnant against 8 of 41 beside intact Y1). The lists are not
  published and IMG/M needs a login.
- **The held-out test** with 784 newer assemblies, which the page calls
  inconclusive and which found some replacements beside remnants.
- **The same-locus comparison** (the same locus with and without Y1, not
  significant on the page) and the **matched test** on 5,312 assemblies.
- **Donor searches** (the page's search for where replacing stretches come
  from: 414 segments, 500 CRISPR spacers, which are short records bacteria
  keep of viruses they met, and 143 Gb of viral DNA) and the test for a bias
  toward the letter A (adenine) at one *Limnospira* locus.

## Differences from the page's method, and limits

The page's programs are not published ("Custom programs"), and it gives no
list of assemblies, no rule for "intact" or "remnant" in its main count, and
no rule for how the flanks are placed or what "unrelated" means. (For its
separate matched test it does give one: a trace of Y1 is any sequence that
matches the Y1 protein domain or at least 50 letters of an intact Y1 gene.
It adds that those classes differ from the main count's.) Every rule below
is therefore mine. All of them are in `scripts/rules.py` and `scripts/pairs.py`.

- **The rules were fixed on a trial set that holds the page's positives.**
  The trial set is 176 genomes: every genome of the six species of the 16
  assemblies the page links, and every genome of the two placeholder genera
  it names. I looked at these loci to learn the layout (where the signature,
  the stop codon, the motif and the Y1 gene lie) and set the cut-offs there.
  So the trial set cannot test the rules: that the eight species are called
  there is partly by construction. What the rules had not seen is every
  other species, which is where the control classes come from.
- **Which genomes.** The page's input is "6,343 cyanobacterial assemblies"
  of GTDB R232, and it gives no list. GTDB release 232 has exactly 6,343
  genomes in the class Cyanobacteriia, so that class is taken as the page's
  set.
- **No gene finder.** A gene end is found by reading all six frames, not
  from the assemblies' own gene lists. A reading frame runs from one stop
  codon to the next.
- **GUN4-type gene end.** The page's signature, in a frame that reaches a
  stop codon on the contig, and whose frame matches the Pfam GUN4 profile
  at or above Pfam's own cut-off (29.2 bits). Two signature matches before
  the same stop codon are one gene end (the one nearer the stop is used).
- **Y1 state** of the 2,000 letters after the stop codon, from a search of
  all reading frames there with the Pfam Y1 profile:
  - *intact*: a match on the opposite strand of at least 23 bits (Pfam's
    cut-off) that covers at least 100 of the profile's 121 positions, in a
    frame with a start codon (ATG, GTG or TTG) at or before the match, not
    cut by a contig end, and ending at most 500 letters after the GUN4 stop;
  - *cut*: the same, but the frame runs off the contig or off the 2,000
    letters searched;
  - *remnant*: any other match of at least 15 bits, on either strand, whose
    frame begins at most 1,000 letters after the GUN4 stop;
  - *none*: nothing of the above.
- **Motif.** A copy with at most two mismatches, on either strand, that
  starts in the 500 letters after the stop codon or up to 16 letters before
  its end. Copies with two mismatches are common by
  chance (finding 3), so "motif alone" is also given with at most one.
- **Conserved tail.** `TCTYGC`, 2 to 5 letters, `AGACTTGT` around the stop
  codon, at most two mismatches in the 14 fixed letters. It is my guess at
  the page's "conserved sequence that follows variable segments"; the page
  does not give the sequence.
- **Which loci are compared.** Within one GTDB species, each GUN4-type gene
  end is cut to a window (800 letters before the end of the signature to
  900 after the stop codon). Identical windows are one haplotype. Every two
  haplotypes of a species that share enough 16-letter words are laid side
  by side through their shared exact words of 12 letters or more, and the
  pair is kept when at least 600 letters match. Loci are not matched by
  position in the genome, so a gene end in one genome can be laid beside a
  different member of the gene family in another genome. Two loci of the
  same genome are never counted as a pair. A locus has a "similar second
  copy" when another locus of its own genome has the same window or shares
  at least 1,000 matched letters with it; finding 8 gives that flag for
  every call.
- **Replacement.** A place between the end of the signature and the end of
  the stop codon where the two sequences each have at least 12 letters that
  are unrelated (best local alignment, +1 per match, −1 per mismatch, −2 per
  gap letter, scores under half the length of the shorter side), and where
  the 600 letters right before it and the 600 right after it are laid side
  by side in full and each hold at most two differences. A stretch that
  holds a letter other than A, C, G or T is never counted. The page's words
  are "at least 12 unrelated nucleotides between 600-nt flanks that each
  had at most two differences".
- **Where the flanks sit is the choice that matters most.** In the main
  rule they sit right beside the unrelated stretch. The other natural
  reading puts them at fixed places (before the signature, after the stop
  codon). The two readings call different pairs: with flanks beside the
  stretch, a three-letter insertion near it counts as three differences and
  the pair is not called. The main rule was fixed before the full count;
  both readings are in the table of finding 9.
- **Comparable pair.** A pair in which a replacement could have been seen:
  it has one, or the 600 letters before the signature end and the 600 after
  the stop codon are near-identical by the same test. Two genomes with the
  very same window are a comparable pair too. A species counts in a class
  when it has at least one comparable pair in it.
- **Class of a pair.** From the more complete of its two loci: intact, then
  cut, then remnant, then motif alone, then none. "None with tail" is the
  part of "none" in which a locus keeps the conserved tail, my reading of
  the page's narrowed control.
- **The rows of the species table are not separate samples.** One species
  can have loci of several classes and is then counted in each. Fisher's
  test is computed as on the page, on these species counts, and treats the
  rows as separate. One variant puts each species in one class only.
  Species also share ancestry, which the test ignores as well.
- **Do not compare my P values closely with the page's.** The page splits
  its counts by Y1 state "post hoc", and my rules were set on the page's
  positives.
- **Metagenome genomes.** Most of these assemblies are put together from
  mixed samples. Such an assembly can join a segment to the wrong flank,
  which is why the page turns to reads. One variant uses isolate genomes
  only (by NCBI's labels).
- **Contig ends.** A Y1 gene that lies beyond the end of a contig is not
  seen, so a gene end close to a contig end can be "none" for that reason
  alone. One variant leaves out every locus near a contig end: fewer than
  1,000 letters of contig before the end of the signature or fewer than
  2,000 after the stop codon.
- **"Unrelated" is not told from "strongly diverged".** A stretch in which
  40% of the letters differ is called about half the time (finding 12).
- **Genome quality** was not scored beyond contig ends.
- **Duplications** (finding 14) are read from comparisons of assemblies
  only, with my own definition of an exact tandem duplication. They come
  from every stored comparison, comparable or not, and each is counted once
  per species.
- GTDB taxonomy and NCBI listings change over time; the lists in
  `data/_listing` are the record of what was used.

## Reproduce

Python 3.12 with numpy and pyhmmer (tested with numpy 2.5.3 and pyhmmer
0.12.3). About 8.2 GB of genome downloads. The scan takes about one hour on
six processor cores, the comparison about six minutes. All commands run from
this folder.

```
pip install -r requirements.txt
python -I scripts/test_cc231.py
```

Lists (GTDB release 232 tables; check them against GTDB's `MD5SUM.txt`), the
NCBI labels, and the three Pfam profiles (in Windows PowerShell write
`curl.exe`):

```
curl --create-dirs -o data/gtdb/sp_clusters_r232.tsv https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/sp_clusters_r232.tsv
curl -o data/gtdb/bac120_taxonomy_r232.tsv.gz https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_taxonomy_r232.tsv.gz
python -I scripts/build_listing.py data/gtdb data/_listing
python -I scripts/ncbi_sizes.py data/_listing/cyano_all.tsv data/_listing/ncbi_report.tsv
python -I scripts/fetch_pfam.py data
```

Genomes, each file checked against NCBI's md5 (run it again to retry any
that failed):

```
python -I scripts/fetch_genomes.py data/_listing/cyano_all.tsv data data/_listing/fetch_log.tsv
```

Scan, comparison and tables:

```
python -I scripts/scan_genomes.py data/_listing/cyano_all.tsv data workers=6
python -I scripts/compare_loci.py data/_listing/cyano_all.tsv data data/compare workers=6
python -I scripts/summary.py data/compare data/_listing results
python -I scripts/census.py data/_listing/cyano_all.tsv data results
python -I scripts/motif_chance.py data/_listing/cyano_all.tsv data results/motif_chance.tsv workers=6
python -I scripts/duplications.py data/compare results
```

Controls:

```
python -I scripts/planted.py data/compare results/control_planted_draw1.tsv n=400 draw=1
python -I scripts/planted.py data/compare results/control_planted_draw2.tsv n=400 draw=2
python -I scripts/planted.py data/compare results/control_planted_draw3.tsv n=400 draw=3
```

The second program, on the trial set and the check set, and its comparison
with the main scripts:

```
python -I scripts/compare_loci.py data/_listing/small_set.tsv data data/compare_small workers=6
python -I second/second.py data/_listing/small_set.tsv data data/second_small
python -I scripts/compare_second.py data/compare_small data/second_small results/second_implementation_trial.tsv
python -I scripts/make_check_set.py data/_listing results
python -I scripts/compare_loci.py data/_listing/check_set.tsv data data/compare_check workers=6
python -I second/second.py data/_listing/check_set.tsv data data/second_check
python -I scripts/compare_second.py data/compare_check data/second_check results/second_implementation.tsv
```

Check of every number in this README against the tables:

```
python -I scripts/check_readme.py
```

## Files

- `scripts/` — the analysis code. `rules.py` and `pairs.py` hold every rule
  and cut-off; `gun4lib.py` the motif, signature and reading-frame code;
  `scan_genomes.py`, `compare_loci.py` and `summary.py` are the three steps;
  `census.py`, `motif_chance.py`, `planted.py` and `duplications.py` the
  side counts and controls; `test_cc231.py` the unit tests;
  `check_readme.py` the check of this README.
- `SPEC.md` — the rules in prose, written for the second program.
- `second/second.py` — the second program, written from `SPEC.md` alone.
- `results/` — the output tables (see below).
- `data/_listing/` — the genome lists with GTDB taxonomy (`cyano_all.tsv`,
  `small_set.tsv`, `page_named.tsv`, `check_set.tsv`), NCBI's labels for each genome
  (`ncbi_report.tsv`) and the download logs with the md5 of every file.

Result tables:

- `species_table.tsv` — per rule and Y1 class: species, species with a
  replacement, pair counts, Fisher's test (findings 6, 9, 11).
- `species_calls.tsv` — main rule: every species and class with its counts
  and the genomes behind each replacement (findings 6, 7, 8, 10).
- `replacement_calls.tsv` — main rule: every replaced pair of haplotypes,
  with letters, flank differences and flags (findings 7, 8).
- `variant_species.tsv` — the species with a replacement under each rule.
- `class_overlap.tsv` — species counted in two classes at once.
- `page_named_genomes.tsv` — the page's 16 linked assemblies.
- `locus_states.tsv`, `census.tsv`, `census_by_order.tsv` — gene ends by Y1
  state, motif and tail; motif copies and their neighbours (findings 2 to 5).
- `motif_chance.tsv` — the scrambled-motif control (finding 3).
- `control_calls.tsv` — calls at the ends of other genes (finding 11).
- `control_planted_draw1.tsv` to `draw3.tsv` — planted control (finding 12).
- `second_implementation.tsv`, `second_implementation_trial.tsv` — the two
  programs compared (finding 13).
- `duplications.tsv`, `duplication_summary.tsv` — finding 14.

Downloaded genomes, profiles and the intermediate files under `data/` are
not stored here; the commands above re-create them.
