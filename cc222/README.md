# Independent re-run of Claude Conjecture #222

An independent computational check of one entry in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog:

> [#222](https://conjectures.claude.com/genome-gazing/222) — Ribosomes may
> bypass hairpin inserts that interrupt conserved genes in a few marine SAR11
> bacteria

This repository is not affiliated with Anthropic. My background is software
engineering, not biology: the counts are reproducible, and the biological
interpretation is left to specialists.

**What was and was not re-run.** The page's idea is that ribosomes (the
cell's protein-making machines) skip over short inserts that sit inside
genes. **Counting cannot test that idea, and this re-run does not test it.**
Counting can only check the three things the idea needs, which is also what
the page offers as support:

| The page's support | Re-run here? |
|---|---|
| Inserts sit inside conserved genes in some SAR11 genomes (genome search) | Yes, in full, with code written from the page's description: all GTDB SAR11 genomes and the newer NCBI ones |
| The inserts stay in the RNA (read counts in 105 RNA runs of 19 studies) | In part: the 18 runs of one of the 19 studies, and the page's splicing control. 10 DNA runs were read as a baseline but hold too few reads. The page does not list its runs |
| The interrupted genes are still under selection (contigs from 2,164 metagenome runs) | Not as on the page (its runs are not listed). A small comparison on the genome assemblies instead |
| No second, whole *infA* in carriers (assemblies, raw single-cell reads, long DNA molecules) | The assemblies only (finding 17) |
| Take-off and landing triplets, hairpin folding | No |

Where the data are the page's own (the 49 genomes it lists, the studies it
names), this is a re-analysis with independent code, not new evidence.

**In short.** The genome part reproduces, with three exceptions given
below. My search finds 57 inserts in 48 of the 1,303 GTDB representative
genomes (page: at least 55 in 48 of 1,251). That match rests on one choice
of mine, since the page gives no number for "GC-rich": at least half of the
stem's pairs G-C. In the newer genomes, 117 of 9,424 (1.2%) have an insert
that breaks the reading frame, and 151 (1.6%) have any call (page: 138 of
8,644, 1.6%). Of the 71 inserts in all GTDB genomes, 69 break the reading
frame, and all 69 lie in one 94,000-letter stretch of the chromosome. No
cultured GTDB strain has one. None of the 69 genomes with an insert in
*infA* has a second, whole copy of the gene in its assembly.

The exceptions: the search calls 42 of the 49 genomes the page lists (the 7
it misses all have the insert near the start of one gene, and a looser pass
recovers 3 of them); no insert is found in the "transiently cultured"
strain the page names; and the frame-breaking inserts of the newer genomes
come from 11 projects, where the page has at least 12. Also, no single rule
tried here gives the page's higher counts from "other detection methods"
(75–105).

The controls support the genome part. At random places the same search
gives 30–40 calls a time, but 98 of 103 are ordinary length differences that
do not break the frame. Of 800 inserts planted in genes the search knows, it
finds 552, and it invents none. Two other groups from the same project have
no frame-breaking insert. A second program written separately gives the
same 71. For 58 of the 69, another genome has the same stretch without the
insert, and the missing letters number exactly what the protein comparison
estimated.

The RNA part reproduces for the one study that was read (18 of the page's
105 runs). All 319 closely matching RNA reads keep the insert (page: 326 of
328 over all studies), which passes the page's preset 90%. Three in five of
these reads are at one gene. The splicing control that the page could not
use for this study works here, and the reads have the direction of RNA, not
of stray DNA. The page's comparison with DNA could not be repeated: the DNA
runs read here hold only 6 reads at these loci.

The selection part was not re-run as on the page; a smaller comparison on
genome assemblies points the same way but more weakly. With the insert cut
out, the changes between interrupted *infA* alleles are mostly silent (36
against 12), on few alleles, and less so than in whole genes. (A silent
change leaves the protein unchanged.) Some of those changes may be older
than the inserts.

None of this tests whether ribosomes bypass the inserts. Counting can show
that an insert is in the DNA and stays in the RNA, not what the ribosome
does with it.

## Terms

- **SAR11**: a group (the order Pelagibacterales) of very common, small
  ocean bacteria.
- **Genome assembly, contig**: a genome as put together from sequencing
  data. Most assemblies here are in pieces (contigs), not one chromosome.
- **GTDB**: the Genome Taxonomy Database, which names bacterial species and
  picks one **representative** genome for each. Release 232 is used.
- **Cultured, single-cell, metagenome**: three ways to get a genome. From
  bacteria grown in the lab; from one cell picked out of seawater; or put
  together from the mixed DNA of a water sample.
- **Hairpin**: a stretch of DNA or RNA that can fold back on itself, because
  its second half is the mirror-complement of its first half. The paired part
  is the **stem**, the part in the middle the **loop**.
- **G-C pair**: letters pair A with T and G with C. G-C pairs hold more
  strongly. "GC-rich" here: at least half of the stem's pairs are G-C. SAR11
  DNA is about 70% A and T, so such stems are unusual in it.
- **Gene, protein, codon, amino acid, reading frame**: a gene is read three
  letters (one codon) at a time, each codon giving one building block (amino
  acid) of the protein. The
  **reading frame** is where the threes start. Extra DNA whose length is not
  a multiple of three **shifts** the frame: everything after it is misread.
- **Stop codon**: one of three codons that end the protein.
- **Insert**: here, a short stretch of extra DNA (38–60 letters) inside a
  gene, holding a hairpin. An insert **breaks the frame** when it shifts it,
  or when it keeps it but contains a stop codon. An insert is **open** when
  it does neither: the gene could simply be read through it.
- **Translational bypassing**: the ribosome stops reading at one codon, slides
  over a stretch of the RNA without reading it, and resumes further on. Known
  from a few viruses and one yeast. The page proposes it for these inserts.
- **tblastn, bit score**: `tblastn` is the standard NCBI program that looks
  for stretches of DNA that would encode something similar to a given
  protein. The bit score says how good a match is; 20 bits is a weak match.
- **Flank**: the 600 letters of DNA on one side of a hairpin.
- **Reference**: the cultured SAR11 strain HTCC1062, whose 1,352 proteins the
  page (and this re-run) compares all other genomes with.
- **Read**: one short piece of sequence (about 150 letters) from a sequencing
  **run**. RNA reads show what is in the cell's RNA, DNA reads what is in
  its genome. Reads come in **pairs** from the two ends of one fragment. In
  a **strand-specific** RNA run the reads keep the direction of the RNA: the
  **sense** direction is the one in which the gene is read.
- **Genus, order**: ranks in the naming of living things. A genus holds
  closely related species; an order is a much wider group.
- **NCBI, ENA**: the public archives the genomes and reads come from. **md5**
  is a checksum they publish for each file. **Logan** is a public collection
  of assemblies made from every run in those archives. **Prodigal** is a
  standard program that predicts the genes of a bacterial genome.
- **Splicing, intron**: in plants, animals and algae, stretches (introns) are
  cut out of the RNA before it is read. Spliced RNA lacks the intron. The
  page uses an alga's introns to show that its method can tell "cut out" from
  "kept".
- **Allele**: one version of a gene.
- **Synonymous change**: a letter change that leaves the protein unchanged.
  **Nonsynonymous**: one that changes it. A gene that still matters collects
  mostly synonymous changes and no stop codons. "Silent" below means
  synonymous.
- **Codes**: `GCA_…` and `GCF_…` name one genome assembly at NCBI, `PRJ…` a
  project that submitted genomes or runs, `SRP…` a sequencing study and
  `SRR…` or `ERR…` one run. `g0475` and the like are this re-run's own
  numbers for the genes of the reference strain.
- **Annotated**: marked in the genome's public description (here, where the
  alga's introns are).
- **Shortest tree**: a way to join a set of alleles so that the total number
  of letter changes along the joins is smallest; each join is one "link".

## Findings

### The genome search

**1. The count in GTDB reproduces.** The search was written from the page's
description: find GC-rich hairpins, take the 600 letters on each side, and
ask `tblastn` whether the two sides match the two halves of one reference
protein, with 38–60 letters too many between them.

| | Page | Re-run |
|---|---|---|
| Representative genomes searched | 1,251 of 1,303 | 1,303 |
| Inserts | at least 55 (53 distinct) | 57 (56 break the frame) |
| Genomes with an insert | 48 (3.8%) | 48 (3.7%); 47 with a frame-breaking one |
| All GTDB SAR11 genomes | — | 71 inserts in 59 of 2,274 genomes (69 in 58 break the frame) |

The page does not say which 52 representatives it left out; all 1,303 are
used here.

**2. Genome by genome, 42 of the page's 49 listed genomes are called.** The
page lists its 48 carriers and the genome with two inserts in one gene. The
re-run calls an insert in 41 of the 48 and both inserts (47 and 53 letters)
in the two-insert genome. The 7 that are not called are all the same case,
the thioredoxin-like gene: the insert sits about 30 amino acids from the
start of a 105-amino-acid protein. In six of them the long piece matches well
(40–51 bits) and ends 10–19 letters from a hairpin, but the short piece is
too short to reach 20 bits; in the seventh both pieces match (34 and 25
bits) but lie 23 amino acids apart in the protein, more than the 10 allowed
here. The page itself says that two of its loci "were assumed to belong to
the thioredoxin-like gene". Finding 8 recovers 3 of the 7 another way. In the other direction, the re-run calls 6
representatives that the page does not list, 5 of them frame-breaking.

**3. The inserts look as the page describes.** In all 2,274 genomes:

- **Length.** One frame-breaking insert has 38 letters, the other 68 have
  42–54 (page: 42–54).
- **Frame.** Of 71 inserts, 49 shift the frame, 20 keep it but hold a stop
  codon, and 2 are open. The 2 open ones are in other genes (see below).
- **Hairpin.** Stems have 9–19 pairs.
- **Genes.** The 69 frame-breaking inserts are in 10 genes (page: nine, not
  listed). All 10 lie in one stretch of the reference chromosome, between
  reference genes 413 and 510: 94,000 of its 1.3 million letters, 98 of its
  1,352 genes. The page also speaks of "one gene cluster".

| Reference gene (NCBI's name for it) | GTDB, all | GTDB, representatives | Newer genomes |
|---|---|---|---|
| g0500, GcrA family cell cycle regulator | 18 | 15 | 28 |
| g0475, translation initiation factor IF-1 (*infA*) | 17 | 12 | 53 |
| g0458, histone deacetylase family protein | 12 | 9 | 10 |
| g0492, S1 RNA-binding domain protein (probably the page's *rpsA*) | 6 | 5 | 6 |
| g0483, exonuclease domain protein | 5 | 5 | 4 |
| g0484, thioredoxin family protein | 4 | 3 | 2 |
| g0413, TlpA family protein disulfide reductase | 3 | 3 | 8 |
| g0482, hypothetical protein | 2 | 2 | 1 |
| g0446, cobaltochelatase CobT-related protein | 1 | 1 | 0 |
| g0510, malate synthase G | 1 | 1 | 0 |
| g0454, peptide deformylase | 0 | 0 | 1 |
| g0824 and g1286 (outside the stretch) | 0 | 0 | 5 |

Frame-breaking inserts only. `results/genes.tsv` has every gene.

**4. At random places the same search finds almost only ordinary length
differences.** As a control, every hairpin was replaced by a stretch of the
same length at a random place on the same contig, and the whole search was
run again, three times.

| Places searched | Calls | Frame-breaking | In the stretch of genes 413–510 |
|---|---|---|---|
| The real hairpins | 71 | 69 | 69 |
| Random places, draw 1 | 33 | 3 | 3 |
| Random places, draw 2 | 40 | 1 | 0 |
| Random places, draw 3 | 30 | 1 | 4 |

So "38–60 letters too many between the two halves of a protein" also
happens without a hairpin, 30–40 times per draw. But 98 of those 103 calls
are open: one genome simply has a few more amino acids than another, in
genes all over the chromosome. Only 5 break the frame, and one of the 5 is
in the stretch. The real calls are the other way round: 69 of 71 break the
frame, all 69 in the stretch. The 2 open calls at real hairpins, and the 35
open ones in the newer genomes (finding 11), look like this background, which
is why frame-breaking inserts are counted separately everywhere here.

**5. Inserts are found under every rule tried, but their number depends on
the thresholds.** The page gives its thresholds only in part: it asks for
"GC-rich" hairpins without a number, and the 50% of G-C pairs used here is my
own choice. At 60% the representatives have 36 inserts in 31 genomes, so the
match with the page's count rests on that choice. The page also says that "other detection methods found
75–105" inserts. Each line changes one thing in the main rule. Cells are
"inserts in genomes"; the last column is the number of calls at random
places under the same rule.

| Rule | GTDB, all | GTDB, representatives | Newer genomes | Random places, 3 draws (GTDB, all) |
|---|---|---|---|---|
| Main rule | 71 in 59 | 57 in 48 | 153 in 151 | 33, 40, 30 |
| Stem of at least 10 pairs (main: 9) | 60 in 54 | 49 in 44 | 99 in 98 | 24, 32, 27 |
| Stem of at least 11 | 42 in 39 | 33 in 31 | 70 in 69 | 15, 17, 11 |
| Stem of at least 12 | 19 in 19 | 15 in 15 | 46 in 46 | 6, 9, 5 |
| G-C pairs at least 60% of the stem (main: 50%) | 46 in 40 | 36 in 31 | 110 in 108 | 14, 18, 13 |
| G-C pairs at least 70% | 18 in 18 | 15 in 15 | 58 in 57 | 6, 7, 3 |
| Any reported match, about 17 bits and up (main: 20) | 84 in 72 | 66 in 57 | 197 in 193 | 50, 71, 51 |
| Both matches at least 30 bits | 63 in 53 | 50 in 43 | 138 in 136 | 24, 29, 19 |
| Both matches at least 40 bits | 59 in 51 | 47 in 41 | 78 in 76 | 18, 23, 13 |
| Insert of 42–54 letters (main: 38–60) | 69 in 57 | 55 in 46 | 139 in 137 | 24, 34, 22 |
| Insert of 30–60 letters | 74 in 62 | 60 in 51 | 156 in 154 | 52, 55, 51 |
| Insert of 20–60 letters | 75 in 63 | 61 in 52 | 161 in 159 | 84, 93, 99 |
| Matches at most 5 amino acids apart in the protein (main: 10) | 69 in 58 | 55 in 47 | 121 in 119 | 14, 21, 19 |
| Matches at most 20 apart | 84 in 72 | 65 in 56 | 222 in 220 | 57, 66, 60 |
| Matches anywhere in the 600 letters, not only next to the hairpin | 273 in 250 | 127 in 108 | 622 in 604 | 302, 319, 350 |
| Anywhere, both at least 30 bits | 166 in 154 | 73 in 64 | 377 in 373 | 147, 158, 167 |
| Anywhere, both at least 40 bits | 140 in 130 | 63 in 55 | 292 in 290 | 78, 92, 109 |

Stricter rules lower the count step by step and never bring it to zero.
Looser rules add mostly background. With inserts down to 20 letters, random
places give more calls (84–99) than the real hairpins (75). With matches
allowed anywhere in the flanks they give more (302–350 against 273), about
as many when both matches score 30 bits (147–167 against 166) and fewer at
40 bits (78–109 against 140). No rule lands in
the page's 75–105 for the representatives: the values go up to 73 and then
jump to 127, and both of those are rules where random places give about as
many calls or more.
Finding 8 counts the inserts another way.

**6. Known-answer control: the search finds about two in three planted
inserts and invents none.** Real insert sequences were pasted into 40 SAR11
genomes in which nothing had been called: 800 into genes that have a
counterpart among the reference proteins, 200 into genes that have none, and
200 between genes.

| Planted | Number | Called | With the right length |
|---|---|---|---|
| In a gene with a counterpart | 800 | 552 (69%) | 542 |
| In a gene without a counterpart | 200 | 0 | — |
| Between genes | 200 | 2 | 2 |
| Calls where nothing was planted | — | 0 | — |

Inserts are missed most often near gene ends and in weakly matching genes: 1
of 58 found when the insert is under 10 amino acids from the nearer end of
the gene, 38 of 76 at 10–19, 93 of 134 at 20–39, 224 of 284 at 40–99, and
196 of 248 further in; 10 of 69 found when the whole gene scores under 100 bits against
the reference, 463 of 585 when it scores 200 or more. (The two "between
genes" calls are places where the reference protein matches although no gene
was predicted.) Misses happen elsewhere too: 52 of the 248 are 100 or more
amino acids from a gene end. So the counts above are undercounts, most of all
for inserts near gene ends, as in the thioredoxin-like gene.

**7. Without the G-C filter nothing more is found.** The main search only
looks at hairpins whose stem is at least half G-C pairs. In 100 genomes (the
59 with a call and 41 others drawn at random) the search was repeated on
every perfect hairpin, whatever its letters.

| Hairpins | Number | Calls | Frame-breaking | In the stretch |
|---|---|---|---|---|
| G-C pairs at least half of the stem | 1,257 | 71 | 69 | 69 |
| G-C pairs under half | 69,361 | 29 | 0 | 1 |

The 29 calls at A-T-rich hairpins are all open, like the calls at random
places. So in these genomes the frame-breaking inserts all carry a GC-rich
hairpin, and the filter hides none.

**8. A check without any protein search confirms most of the inserts, and
adds some in the thioredoxin-like gene.** For each hairpin, the stretch around it
(100 letters on each side) was looked up in all 11,698 genomes through exact
16-letter words. Where another genome has the two sides closer together, it
has the gene without the insert, and the missing letters can be read off
directly. The other genome's stretch may differ in up to 15% of the letters
compared; SAR11 genomes differ that much.

| | GTDB | Newer genomes |
|---|---|---|
| Frame-breaking calls of the main search | 69 | 118 |
| Of them, some other genome has the gene without the insert | 58 | 90 |
| Of them, missing letters = the length estimated from the protein | 58 | 90 |
| Of them, hairpin inside the missing letters | 58 | 90 |
| Open calls with such a shorter version elsewhere | 0 of 2 | 1 of 35 |

- The inserts are 42–54 letters at the DNA level too. For the other 11 GTDB
  calls (6 in GcrA) no genome was found that has the same stretch without
  the insert; that does not show them wrong.
- The 15% limit decides how many calls find a partner, not whether the
  lengths agree. With a limit of 10% the confirmed calls are 46 and 82, with
  20% they are 61 and 96, and at each limit every one of them has exactly
  the length estimated from the protein (`results/dna_check_limits.tsv`).
- The same check was run on hairpins that the main search could not call:
  those where only one side matches a protein, and those passing only the
  loosest rules. In GTDB it shows 22 more inserts of 38–60 letters with the
  hairpin inside: 17 in the thioredoxin-like gene (46–52 letters) and 5 in
  the S1 gene (38 or 41). 3 of the 7 page-listed genomes that the main search
  missed (finding 2) are among them, each with a 51-letter insert.
- Counting only inserts shown at the DNA level (58 of the 69, plus these
  22), GTDB has 80 inserts in 73 genomes, and the representatives 60 in 55 (page: 86 in 70 with its second search, and
  75–105 with "other detection methods"). The thioredoxin-like gene becomes
  the commonest, with 19.
- Not counted: 19 places in the S1 gene where other genomes are 88–130
  letters shorter around a hairpin. That is outside every length range the
  page gives (its widest search reports 25–62), and 3 of them sit at 130,
  the limit of this check. With them the representatives would have 76 in 71.

**9. A search that asks for no hairpin finds most of the same inserts, and a
few whose stem is shorter.** The 13 genes of the table in finding 3 were searched
in every genome with the reference proteins alone. An insert is called where
two pieces of one protein lie 38–60 letters further apart in the DNA than in
the protein, hairpin or not.

| | GTDB | Newer genomes |
|---|---|---|
| Frame-breaking calls of the main search | 69 | 118 |
| Found again without asking for a hairpin | 60 | 100 |
| Further frame-breaking calls, both pieces at least 30 bits | 10 | 10 |
| Further open calls, both pieces at least 30 bits | 2 | 41 |

- The calls not found again have one weak piece (thioredoxin-like, TlpA and
  GcrA genes); this search matches without gaps and is stricter there.
- In GTDB all 10 further frame-breaking calls (in 9 genomes: 4 in the
  histone deacetylase gene, 2 in *infA*) hold a perfectly paired stem of 5–8
  pairs, 5 or 6 of them G-C. They look like the same kind of insert with a
  stem under the 9 pairs that the main search asks for. So the main rule
  misses roughly one insert in eight of this kind.
- In the newer genomes 4 of the 10 hold such a stem (5–8 pairs, at least
  half G-C); the other 6 do not.
- With pieces down to 20 bits this search gives many more calls (106
  further ones in GTDB, 286 in the newer genomes), most of them open. It has
  no random-place control, so only the well-matched ones are counted here.
- Adding up the three routes (all 69 frame-breaking calls of the main
  search, the 22 further ones of finding 8 and these 10),
  GTDB has 101 inserts in 86 genomes, and the representatives 80 in 67. That
  is inside the page's 75–105 for "other detection methods". But the page
  does not say what those methods were, the three routes were put together
  after seeing the results, and the third has no random-place control, so
  the match in number means little. 45 of the page's 49 listed genomes are
  covered; 4 are still not found.

**10. Who carries them: no cultured GTDB strain, and mostly one project.**

| | Page | Re-run |
|---|---|---|
| Cultured GTDB strains with an insert | 0 of 66 | 0 of 123 genomes that NCBI does not mark as single-cell or metagenome |
| Carriers from the one single-cell project | 75 of 79, among 2,208 genomes | 55 of 58, among 2,274 genomes |

The project is PRJEB33281, a survey of single ocean cells. It supplies 1,464
of the 2,274 GTDB SAR11 genomes: 55 of them (3.8%) carry a frame-breaking
insert, against 3 of the other 810 (0.4%). All 58 carriers are in the genus
*Pelagibacter*. The calls are not at contig ends (none of 69 within 100
letters of an end, 2 within 600), and carriers are not more fragmented than
other genomes (median 39 contigs against 38).

**11. The newer genomes reproduce, at a slightly lower rate, and widen the
sources.** NCBI listed
9,424 SAR11 assemblies in the page's date range on the day of the download
(page: 8,644).

| | Page | Re-run |
|---|---|---|
| Newer genomes with an insert | 138 of 8,644 (1.6%) | 117 of 9,424 (1.2%) with a frame-breaking one; 151 (1.6%) with any call |
| Projects they come from | at least 12 | 11 (frame-breaking); 21 (any call) |

- Of the 117, 74 are genomes assembled from metagenomes, 42 are single-cell
  genomes and 1 is labelled as an isolate, which is how cultured strains are
  labelled (GCA_061350185.1). It is a 418,000-letter partial genome in 54
  pieces, filed under a single-cell project, so it is probably a single-cell
  genome with the wrong label; this was not checked further. The largest groups
  come from three projects other than the GTDB one: 43 of 1,675 genomes of
  PRJNA1259050, 33 of 1,525 of PRJEB103743 and 21 of 106 of PRJEB72907.
- 113 of the 118 frame-breaking inserts are in the same stretch of genes as
  in GTDB. The 5 others (genes g0824 and g1286) have no support from the
  DNA-level check of finding 8, and 3 of them lie within 600 letters of a
  contig end.
- 28 of the 118 lie within 600 letters of a contig end (6 within 100).
  Metagenome contigs are short. Each call still has a protein match on both
  sides.
- The 35 calls that do not break the frame are mostly two genes (16 in an
  ammonium transporter, 12 in a hypothetical protein). Only 1 of the 35 has
  a shorter version in any other genome (finding 8), against 90 of the 118
  frame-breaking ones. They look like ordinary length differences from the
  reference, not inserts.
- All 53 *infA* inserts in the newer genomes have 54 or 48 letters and keep
  the frame but hold a stop codon. In GTDB, 14 of 17 shift the frame.
- **Not reproduced: the carrier "from a transient culture".** The page says
  one newer carrier is "from a transient culture", and names the transiently
  cultured strain GE-M12 (GCA_978020475.1) among its newer genomes; I take
  that strain to be the carrier. The re-run finds no insert in it. A separate search of that genome
  with all 1,352 reference proteins, with no hairpin asked for, finds no
  split gene among the 13 genes of the table above: 10 match in one piece
  over nearly their whole length (*infA* and the GcrA, S1 and thioredoxin
  genes among them), 2 match only in part and 1 not at all
  (`results/split_genes_GE-M12.tsv`). The only split it finds anywhere is
  16 letters in another gene (g0145), below the insert lengths. This strain is a distant relative of
  the reference, so a weakly matching gene could hide an insert. If the page
  means another genome, it does not say which.

**12. Two other groups from the same project have no frame-breaking
insert.** The same search, with each group's own reference proteins, was run
on every GTDB genome of the single-cell project in two other groups of small
ocean bacteria.

| Group | Genomes | Hairpins checked | Inserts called | Frame-breaking |
|---|---|---|---|---|
| SAR11 genomes of the same project | 1,464 | — | 68 | 66 |
| Order HIMB59 (once counted as SAR11) | 265 | 5,206 | 7 | 0 |
| *Prochlorococcus* | 172 | 2,240 | 0 | 0 |

The 7 HIMB59 calls are one and the same open 45-letter stretch in a
transporter gene. So the inserts are not something this project's method
produces in every small genome.

**13. A second program, written separately, gives the same calls.** A
separate AI agent wrote a second implementation from a prose specification
(`SPEC.md`) without seeing the first program. On all 2,274 GTDB genomes it
calls the same 71 inserts, with the same gene, insert length, stem length,
G-C pairs and frame label in 71 of 71. It covers the main search only, not
the controls, the read counts or the allele comparison.

### The RNA

Read here: all 18 RNA runs of study SRP562826 and 10 DNA runs of studies
SRP541958 and SRP471738 (5 each, drawn with a fixed seed), 102 GB in 56
files, each checked against ENA's md5. Reads are counted at the GTDB loci of
this re-run, so the loci are not exactly the page's. Only loci with an
insert count: the calls of the main search, and the further hairpins where
finding 8 shows an insert. A read counts when it matches at least 30 letters
on each side of the insert with at most 1 mismatch per side.

**14. In this study every closely matching RNA read keeps the insert.** The
page set two things beforehand: retention above 90%, and a comparison with
DNA.

| | Page | Re-run |
|---|---|---|
| RNA reads that keep the insert | 326 of 328 in 105 runs (99.4%) | 319 of 319 in the 18 runs |
| Of them from study SRP562826 | 200 sense reads, all keeping it | 319 (297 in the sense direction) |
| Loci with reads | about 35 | 24 |
| DNA reads that keep the insert | all 68 at *infA* | 6 of 6, at 6 loci (1 at *infA*) |

- The 90% threshold is passed. The comparison with DNA is not reproduced:
  the 10 DNA runs hold only 6 reads at these loci, too few to compare with.
- The 319 reads are 291 read pairs. 272 are at calls of the main search and
  47 at the further loci. The result rests mostly on one gene: thioredoxin-like
  189, GcrA 73, *infA* 23, S1 18, histone deacetylase family 11, exonuclease
  domain 4, TlpA family 1. *infA*, the page's main example, has 23 reads.
- Not counted: 111 more RNA reads that run through hairpins where no insert
  is shown (looser hits of the search). There is nothing to lose there.
- The result does not hang on the mismatch cutoff, which the page calls
  exploratory. With no mismatch allowed: 166 kept, 0 without the insert.
  With up to 2 per side: 477 and 3 (99.4%). Up to 3: 625 and 5 (99.2%).
  With 24 letters per side instead of 30: 418 and 0. With 40: 146 and 0.
  In DNA: 11 and 1 with up to 2 mismatches, 15 and 3 with up to 3.
- A read that keeps the insert must cover more letters than one that lacks
  it, so it has fewer chances to be counted. Corrected for that, the looser
  rules give 99.7% and 99.7% (`results/reads_summary.tsv`).

**15. The splicing control works in this study.** The page says this study
had "no usable splicing control". With every annotated intron of
*Micromonas commoda* instead of 60, 35 introns have reads: 1,631 reads
across a spliced junction, and 1 and 51 across the two ends of an unspliced
intron (1.6% unspliced, taking the mean of the two ends; page: about 1% in
two other studies). Of the 15 introns with 10 or more reads, 14 are mostly
spliced; the last has 38 reads at one end only and no spliced read, and
probably matches something else. So in the same runs, RNA that should lose
a stretch has lost it, and RNA at the inserts has not. (The 10 DNA runs hold
9 reads across a spliced junction and 25 across unspliced ones. Spliced reads
are not expected in DNA; they were not looked into.)

**16. The insert reads are RNA, not stray DNA.** The page notes "possible DNA
contamination" for this study. Its libraries keep the direction of the RNA.
Of the 319 insert reads, 297 (93.1%) have the direction that RNA of the gene
must have. For the spliced *Micromonas* reads, which can only be RNA, it is
1,501 of 1,631 (92.0%). Stray DNA would give about half, so it does not
explain the insert reads.

### Selection

The page counts changes in contigs assembled from 2,164 metagenome runs,
which it does not list. Here the alleles of *infA* are taken from the 11,698
genome assemblies instead. The gene's first and last 7 amino acids are left
out, because the search program drops ends that differ; 52 of its 66 codons
are compared.

**17. No carrier genome has a second, whole *infA*.** 69 genomes have an
insert in *infA* (16 in GTDB, 53 newer; page: 13 and 54). None of the 69 has
another copy without the insert anywhere in its assembly, while 7,277 other
genomes have a whole copy. Most of these assemblies are incomplete, so one
genome proves little; 69 in a row is harder to put down to missing pieces.

**18. With the insert cut out, the gene reads through, and its changes are
mostly silent, but less so than in whole genes. The numbers are small.** In
64 of the 69 carriers, cutting out exactly the letters that finding 8 found
(47–54 of them) leaves the 52 compared codons in frame. 63 of the 64 have no
stop codon; one has a stop at the codon where the insert was.

| *infA* | Page (contigs) | Re-run (genome assemblies) |
|---|---|---|
| Interrupted alleles: silent against protein-changing changes | 162 against 36 | 36 against 12 (29 distinct alleles) |
| Whole alleles | 118 against 32 | 5,250 against 402 (2,772 distinct alleles) |
| New stop codons, interrupted alleles | 0, where 30–35 would be expected | 1, where 2 would be expected |
| New stop codons, whole alleles | — | 2, where 266 would be expected |

- Changes were counted along the shortest tree joining the distinct alleles
  of each class, leaving out links of more than 10 letters.
- If changes fell at random, about 11 of the 49 in the interrupted alleles
  would be silent; 36 are. That is the direction of the page's result.
- It is weaker than on the page. On the page the interrupted alleles look
  like the whole ones (18% and 21% of the changes alter the protein). Here
  a quarter of the changes in the interrupted alleles alter the protein,
  against 7% in the whole alleles. And with 49 changes the stop-codon test
  cannot tell anything here: 2 expected, 1 seen.
- The page reports a similar comparison of its own in its limitations: "In
  a smaller comparison of related genomes, selection could predate
  insertion, and infA changes were mostly nonsynonymous, unlike those in
  contigs." This re-run, also on genomes, finds them mostly silent. It
  cannot say why the two differ; the page does not describe that comparison.
- The page's caveat holds here too: some of the silent changes may be older
  than the inserts. So this shows that the gene was kept intact along these
  lineages, not that it is kept intact today with the insert in it.
- For the thioredoxin-like gene no interrupted allele could be put back
  together this way, so nothing is said about it. Its whole alleles show
  2,370 silent against 291 protein-changing changes and no stop.

**19. The inserts are also in contigs assembled by others from seawater
DNA.** In the Logan assemblies of 5 metagenome runs of two of the page's
studies, the main search calls a frame-breaking *infA* insert in the
contigs of 4 runs (54, 47, 47, and 54 and 53 letters). This only shows the
inserts outside the genome databases; 5 runs are far too few for the page's
selection count.

## Not re-run

- **The bypass idea itself.** Nothing here shows what a ribosome does at an
  insert. Reads and genomes can show that an insert is in the DNA and stays
  in the RNA; they cannot show that a full-length protein is made.
- **Most of the RNA evidence.** The page counts reads in 105 RNA runs of 19
  studies, in 135 runs of a wider survey and in 7 runs of the Tara Oceans expedition. It names
  the studies but not the runs. Read here: the 18 runs of one study,
  SRP562826, picked before any read was counted because the page says it
  gave 200 of its 265 strand-specific reads. The other six strand-specific
  studies were not read.
- **The DNA baseline.** 10 runs of 2 of the page's 11 studies were read
  (page: 47 runs), and they hold too few reads at the insert loci to serve
  as a baseline (finding 14).
- **The page's two comparisons of insert-free reads**: how far they differ
  from the insert-carrying genome (1,404 of 1,451 DNA reads at six or more
  positions), and their share in RNA and DNA in a separate alignment (2.3%
  against 2.5%). Only closely matching reads are counted here.
- **The selection counts from contigs** of 2,164 metagenome runs and raw
  reads of 446 more. The runs are not listed. Finding 18 compares alleles in
  the genome assemblies instead, and finding 19 looks at the contigs of 5
  runs only.
- **Take-off and landing triplets** (8 of 35 in the thioredoxin-like gene, 53
  of 58 elsewhere).
- **Raw single-cell reads and long DNA molecules** searched for an intact
  second *infA* (37 of 38 cells).
- **Folding of the inserts.** A hairpin here is only a stretch whose two
  ends pair letter by letter; no folding program was run.
- **The page's second and third searches** ("other profiles", 86 inserts in
  70 genomes). A profile is a model of one protein family built from many
  sequences; the page's profiles are not given. Findings 8 and 9 are looser
  passes of my own.
- **RNA contigs** at 20 loci.

## Differences from the page's method, and limits

- **"GC-rich hairpin" is my reading.** The page's program is not published.
  Here a hairpin is a perfect inverted repeat: a stem of at least 9 pairs
  with no mismatch, a loop of at least 3 letters, at most 60 letters in all,
  and at least half of the pairs G-C. Finding 9 shows what this leaves out.
- **One cut was added.** The two matching pieces must lie within 10 amino
  acids of each other in the protein. Without it, unrelated weak matches on
  the two sides are called (273 instead of 71; finding 5). It was added
  after the first 90 genomes, before the full search.
- **A `tblastn` setting had to be fixed.** By default the weakest matches
  that `tblastn` reports depend on how many sequences are searched in one
  go, so a genome's result changed with the genomes searched beside it. This
  showed up when a control run lost calls. The search space is therefore fixed
  (`-searchsp 1000000`), which makes every genome's result independent of
  the others. The second program checks this on 12 genomes: with the
  setting, 0 of 35,288 reported matches differ between searching them
  together and one at a time; without it, 31,057 of 36,051 differ, 3,487 of
  them at 20 bits or more (`results/batch_check.txt`). All numbers here are
  from after the fix.
- **Reference proteins.** The page uses "1,352 predicted proteins" of
  HTCC1062. Prodigal predicts exactly 1,352, numbered here g0001 to g1352 in
  chromosome order; g0484 is a thioredoxin family protein, as the page's
  "gene 484".
- **The newer genomes** were searched like the GTDB ones. The page searched
  them with profiles of its nine genes.
- **"Cultured"** is taken from NCBI's labels: a genome counts as cultured
  when NCBI marks it neither as single-cell nor as from a metagenome. By
  that rule one newer carrier counts as cultured, probably wrongly (finding
  11).
- **The stretch of genes 413–510** was noticed in the results, not set
  beforehand.
- **Reads were captured with words from the first version of the search**
  (before the `tblastn` fix), and counted with the final loci. Final loci
  whose words were not all in the capture list are left out of the read
  counts (22 of 208, none of them a locus of the main search).
- **Three defects were found by a code review after the first full run, and
  fixed before the numbers given here.** The mismatch limit of the DNA-level
  check was applied to a longer stretch than the letters compared; it is now
  15% of the letters compared, and the confirmed counts (58 and 90) are the
  same as before. The search without a hairpin counted a few places twice
  and could let a poorer pair of matches hide a better one; its well-matched
  counts (10 and 10) did not change. The read counter could miss a read
  without the insert that had two or three mismatches in a short side; the
  fix added one such read, in DNA under the loosest rule, and none in RNA.
- **A text review found that the first draft counted reads at hairpins with
  no insert.** 111 RNA reads at such places were taken out of the count
  (finding 14).
- **Read rule.** A read counts when it matches at least 30 letters on each
  side of the insert place with at most one mismatch per side. It is
  "retained" when it runs through the insert and "removed" when the two
  sides are joined with the insert missing. A retained read has to cover the
  insert as well, so it has fewer chances than a removed one; the corrected
  percentages weigh each read by its number of chances.
- **Splicing control.** Every annotated intron of *Micromonas commoda* is
  used (5,262), not the page's 60, with 30-letter words across each junction.
- **Allele comparison.** Changes are counted along a tree that joins each
  sequence to its nearest neighbour. A change on an inner branch can be
  counted more than once.
- **The second program** covers the main search only.
- **Genome quality** (how complete or contaminated an assembly is) was not
  scored beyond contig counts and contig ends.
- GTDB taxonomy and NCBI listings change over time; the lists in
  `data/_listing` are the record of what was used.

## Reproduce

Python 3.12 with numpy, pyrodigal, pyhmmer and zstandard; NCBI BLAST+ 2.17.0
(only `tblastn` is used; unpack NCBI's build for your system into
`data/tools/`); GNU grep. About 4 GB of genome downloads. About 108 GB of
reads and contigs are read on the fly and not kept. The searches take about
8 hours on 3 processor cores. All commands run from this folder.

```
pip install -r requirements.txt
python -I scripts/test_cc222.py
```

Lists (GTDB release 232 tables; check them against GTDB's `MD5SUM.txt`):

```
curl --create-dirs -o data/gtdb/sp_clusters_r232.tsv https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/sp_clusters_r232.tsv
curl -o data/gtdb/bac120_taxonomy_r232.tsv.gz https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_taxonomy_r232.tsv.gz
python -I scripts/build_listing.py data/gtdb/sp_clusters_r232.tsv data/gtdb/bac120_taxonomy_r232.tsv.gz data/_listing/page_named_genomes.tsv data/_listing
python -I scripts/outside_listing.py data/gtdb/bac120_taxonomy_r232.tsv.gz data/_listing
python -I scripts/ncbi_listing.py accessions data/_listing/sar11_all.tsv data/_listing/sar11_all_ncbi.tsv
python -I scripts/ncbi_listing.py taxon 54526 2025-09-03 2026-12-03 data/_listing/ncbi_newer_raw.tsv
python -I scripts/make_sets.py newer data/_listing/ncbi_newer_raw.tsv data/_listing/newer_set.tsv
```

Genomes, each file checked against NCBI's md5, and the reference proteins:

```
python -I scripts/fetch_genomes.py data/_listing/sar11_all.tsv data data/_listing/fetch_log_gtdb.tsv
python -I scripts/fetch_genomes.py data/_listing/newer_set.tsv data data/_listing/fetch_log_newer.tsv
python -I scripts/fetch_genomes.py data/_listing/outside_set.tsv data data/_listing/fetch_log_outside.tsv
python -I scripts/fetch_genomes.py data/_listing/micromonas.tsv data data/_listing/fetch_log_micromonas.tsv
python -I scripts/make_queries.py data/genomes/GCF_000012345.1/GCF_000012345.1_ASM1234v1_genomic.fna.gz data/genomes/GCF_000012345.1/GCF_000012345.1_ASM1234v1_genomic.gff.gz data/ref/htcc1062_prodigal
python -I scripts/make_queries.py data/genomes/GCA_000299115.1/GCA_000299115.1_ASM29911v1_genomic.fna.gz data/genomes/GCA_000299115.1/GCA_000299115.1_ASM29911v1_genomic.gff.gz data/ref/himb59_prodigal
python -I scripts/make_queries.py data/genomes/GCF_000015645.1/GCF_000015645.1_ASM1564v1_genomic.fna.gz data/genomes/GCF_000015645.1/GCF_000015645.1_ASM1564v1_genomic.gff.gz data/ref/as9601_prodigal
```

The search (findings 1–3, 5, 10, 11):

```
python -I scripts/scan_genomes.py data/_listing/sar11_all.tsv data data/ref/htcc1062_prodigal.faa data/scan_gtdb 3 tool=tblastn tblastn=data/tools/ncbi-blast-2.17.0+/bin/tblastn
python -I scripts/call_loci.py data/scan_gtdb data/_listing/sar11_all.tsv data/ref/htcc1062_prodigal.tsv data/calls_gtdb data=data
python -I scripts/call_loci.py data/scan_gtdb data/_listing/sar11_reps.tsv data/ref/htcc1062_prodigal.tsv data/calls_gtdb_reps data=data
python -I scripts/scan_genomes.py data/_listing/newer_set.tsv data data/ref/htcc1062_prodigal.faa data/scan_newer 3 tool=tblastn tblastn=data/tools/ncbi-blast-2.17.0+/bin/tblastn
python -I scripts/call_loci.py data/scan_newer data/_listing/newer_set.tsv data/ref/htcc1062_prodigal.tsv data/calls_newer data=data
python -I scripts/split_genes.py data/tools/ncbi-blast-2.17.0+/bin/tblastn data/ref/htcc1062_prodigal.faa data/ref/htcc1062_prodigal.tsv data/genomes/GCA_978020475.1/GCA_978020475.1_GE-M12_genomic.fna.gz data/split/GCA_978020475.1.tsv
```

Random places (finding 4), the search without the G-C filter (7) and the
other groups (12):

```
python -I scripts/scan_genomes.py data/_listing/sar11_all.tsv data data/ref/htcc1062_prodigal.faa data/scan_gtdb_decoy1 3 tool=tblastn tblastn=data/tools/ncbi-blast-2.17.0+/bin/tblastn decoy=1
python -I scripts/call_loci.py data/scan_gtdb_decoy1 data/_listing/sar11_all.tsv data/ref/htcc1062_prodigal.tsv data/calls_gtdb_decoy1 data=data
python -I scripts/make_sets.py gc_subset data/_listing/sar11_all.tsv data/calls_gtdb/genome_counts.tsv data/_listing/at_subset.tsv
python -I scripts/scan_genomes.py data/_listing/at_subset.tsv data data/ref/htcc1062_prodigal.faa data/scan_at 3 tool=tblastn tblastn=data/tools/ncbi-blast-2.17.0+/bin/tblastn min_gc=0 batch=5
python -I scripts/call_loci.py data/scan_at data/_listing/at_subset.tsv data/ref/htcc1062_prodigal.tsv data/calls_at data=data set=min_gc:0
python -I scripts/call_loci.py data/scan_gtdb data/_listing/at_subset.tsv data/ref/htcc1062_prodigal.tsv data/calls_at_gc50 data=data
python -I scripts/scan_genomes.py data/_listing/outside_HIMB59.tsv data data/ref/himb59_prodigal.faa data/scan_outside/HIMB59 3 tool=tblastn tblastn=data/tools/ncbi-blast-2.17.0+/bin/tblastn
python -I scripts/call_loci.py data/scan_outside/HIMB59 data/_listing/outside_HIMB59.tsv data/ref/himb59_prodigal.tsv data/calls_outside/HIMB59 data=data
python -I scripts/scan_genomes.py data/_listing/outside_Prochlorococcus.tsv data data/ref/as9601_prodigal.faa data/scan_outside/Prochlorococcus 3 tool=tblastn tblastn=data/tools/ncbi-blast-2.17.0+/bin/tblastn
python -I scripts/call_loci.py data/scan_outside/Prochlorococcus data/_listing/outside_Prochlorococcus.tsv data/ref/as9601_prodigal.tsv data/calls_outside/Prochlorococcus data=data
```

(The two random-place commands are repeated with `decoy=2` and `decoy=3` and
the folder names changed to match.)

The DNA-level check (finding 8) and the search without a hairpin (9):

```
python -I scripts/make_words.py data/scan_gtdb data/_listing/sar11_all.tsv data/ref/htcc1062_prodigal.tsv data data/loci/gtdb G
python -I scripts/make_words.py data/scan_newer data/_listing/newer_set.tsv data/ref/htcc1062_prodigal.tsv data data/loci/newer N
python -I scripts/join_tables.py data/loci/all.windows.tsv data/loci/gtdb.windows.tsv data/loci/newer.windows.tsv
python -I scripts/boundaries.py data/loci/all.windows.tsv data data/bounds/all data/_listing/sar11_all.tsv data/_listing/newer_set.tsv
python -I scripts/boundaries.py inserts data/loci/all.windows.tsv data/bounds/all.alleles.tsv data/bounds/all_0.10.inserts.tsv 0.10
python -I scripts/boundaries.py inserts data/loci/all.windows.tsv data/bounds/all.alleles.tsv data/bounds/all_0.15.inserts.tsv 0.15
python -I scripts/boundaries.py inserts data/loci/all.windows.tsv data/bounds/all.alleles.tsv data/bounds/all_0.20.inserts.tsv 0.20
python -I scripts/split_scan.py data/_listing/sar11_all.tsv data data/ref/htcc1062_prodigal.faa g0413,g0446,g0454,g0458,g0475,g0482,g0483,g0484,g0492,g0500,g0510,g0824,g1286 data/tools/ncbi-blast-2.17.0+/bin/tblastn data/split/gtdb.tsv 3
python -I scripts/split_scan.py data/_listing/newer_set.tsv data data/ref/htcc1062_prodigal.faa g0413,g0446,g0454,g0458,g0475,g0482,g0483,g0484,g0492,g0500,g0510,g0824,g1286 data/tools/ncbi-blast-2.17.0+/bin/tblastn data/split/newer.tsv 3
```

Planted inserts (finding 6). The planted genomes were made from the first
version of the search; its two tables are kept in `data/_listing`:

```
python -I scripts/planted.py make data/_listing/sar11_all.tsv data/_listing/planted_input_genome_counts.tsv data data/_listing/planted_input_inserts.tsv data/ref/htcc1062_prodigal.faa data/planted
python -I scripts/scan_genomes.py data/planted/planted.tsv data/planted data/ref/htcc1062_prodigal.faa data/planted/scan 3 tool=tblastn tblastn=data/tools/ncbi-blast-2.17.0+/bin/tblastn
python -I scripts/call_loci.py data/planted/scan data/planted/planted.tsv data/ref/htcc1062_prodigal.tsv data/planted/calls data=data/planted
python -I scripts/planted.py score data/planted data/planted/calls/loci.tsv data/planted/score.tsv
```

The second program (finding 13):

```
python -I second/test_second.py
python -I second/second.py --list data/_listing/sar11_all.tsv --genomes data/genomes --ref data/ref/htcc1062_prodigal.faa --tblastn data/tools/ncbi-blast-2.17.0+/bin/tblastn --out data/second
```

The reads (findings 14–16). `pick_runs.py` draws the runs; the word list is
the one the reads were captured with (see "limits"):

```
python -I scripts/pick_runs.py data/sra data/_listing
python -I scripts/fetch_genomes.py data/_listing/micromonas.tsv data data/_listing/fetch_log_micromonas.tsv
python -I scripts/micromonas_words.py data/genomes/GCF_000090985.2/GCF_000090985.2_ASM9098v2_genomic.fna.gz data/genomes/GCF_000090985.2/GCF_000090985.2_ASM9098v2_genomic.gff.gz data/reads/micromonas
python -I scripts/stream_reads.py data/_listing/read_runs.tsv data/_listing/capture_words.txt data/reads/hits 3
python -I scripts/count_reads.py data/reads/hits data/_listing/read_runs.tsv data/loci/gtdb.windows.tsv data/bounds/all.inserts.tsv data/reads/micromonas.introns.tsv data/reads/counts data/_listing/capture_words.txt
```

The alleles and the contig check (findings 17–19). The contig stream was
stopped by hand after 5 runs; `data/_listing/logan_set.tsv` lists them. Its
word list (`logan_words.txt`) was made by `allele_words.py` from the *infA*
alleles of the first version of the search, and is kept as it was used:

```
python -I scripts/alleles.py extract g0475 data/tools/ncbi-blast-2.17.0+/bin/tblastn data/ref/htcc1062_prodigal.faa data data/alleles/infA lists=data/_listing/sar11_all.tsv,data/_listing/newer_set.tsv loci=data/loci/all.windows.tsv:data/bounds/all.inserts.tsv
python -I scripts/alleles.py compare data/alleles/infA
python -I scripts/alleles.py extract g0475 data/tools/ncbi-blast-2.17.0+/bin/tblastn data/ref/htcc1062_prodigal.faa data data/alleles/infA_core lists=data/_listing/sar11_all.tsv,data/_listing/newer_set.tsv loci=data/loci/all.windows.tsv:data/bounds/all.inserts.tsv trim=7
python -I scripts/alleles.py compare data/alleles/infA_core
python -I scripts/logan_contigs.py data/_listing/logan_runs.tsv data/_listing/logan_words.txt data/logan 3
python -I scripts/scan_genomes.py data/logan/logan_set.tsv data/logan data/ref/htcc1062_prodigal.faa data/scan_logan 3 tool=tblastn tblastn=data/tools/ncbi-blast-2.17.0+/bin/tblastn
python -I scripts/call_loci.py data/scan_logan data/logan/logan_set.tsv data/ref/htcc1062_prodigal.tsv data/calls_logan data=data/logan
```

(The two `alleles.py` pairs are repeated for the thioredoxin-like gene, with
`g0484` and the prefixes `data/alleles/trx` and `data/alleles/trx_core`.)

The tables and the number check:

```
python -I scripts/summary.py
python -I second/check_batches.py data/ref/htcc1062_prodigal.faa data/tools/ncbi-blast-2.17.0+/bin/tblastn data/genomes data/second/batch_check GCA_002732835.1 GCA_003210015.1 GCA_003210075.1 GCA_902518155.1 GCA_902519945.1 GCA_902520215.1 GCA_950071225.1 GCA_964624295.1 GCA_965235975.1 GCA_965236175.1 GCA_965236195.1 GCF_000384455.1 > results/batch_check.txt
python -I scripts/check_readme.py
```

`-I` runs Python in isolated mode, so that nothing in the download folder can
be picked up as code.

Run a second time, in a copy of this folder holding only the files in the
repository:

- the tests of both programs;
- `build_listing.py`, `outside_listing.py`, `make_sets.py newer` and
  `pick_runs.py` (with a fresh download of the run tables): the same 9 list
  files, byte for byte;
- `fetch_genomes.py`, `make_queries.py`, `scan_genomes.py` and `call_loci.py`
  on 8 GTDB genomes downloaded again: the same reference proteins and the
  same 6 calls as in the full run;
- `summary.py` on the data of the full run: the same 32 tables that it
  writes, byte for byte; and `check_readme.py`.

Not run a second time: the full downloads and searches, the reading of the
runs and contigs, `ncbi_listing.py` (NCBI's answer changes from day to day),
the planted-insert, allele and DNA-level commands, the search of strain
GE-M12 for split genes and the batch-size check (the other 2 files in
`results/`).

## Files

- `SPEC.md` — the rule of the main search in prose; the second program was
  written from it.
- `data/_listing/page_named_genomes.tsv` — the 50 genomes the page names
  (made by hand from the page).
- `data/_listing/sar11_all.tsv`, `sar11_reps.tsv`, `small_set.tsv` — the GTDB
  SAR11 genomes, written by `build_listing.py`; `sar11_all_ncbi.tsv` — what
  NCBI says about each (project, source, contigs).
- `data/_listing/ncbi_newer_raw.tsv`, `newer_set.tsv` — the newer genomes as
  NCBI listed them on the day of the download.
- `data/_listing/outside_set.tsv`, `outside_HIMB59.tsv`,
  `outside_Prochlorococcus.tsv`, `outside_set_ncbi.tsv` — the comparison
  groups.
- `data/_listing/at_subset.tsv` — the 100 genomes of the search without the
  G-C filter.
- `data/_listing/planted_input_genome_counts.tsv`,
  `planted_input_inserts.tsv` — the two tables the planted genomes were made
  from.
- `data/_listing/read_runs.tsv`, `logan_runs.tsv`, `logan_set.tsv`,
  `logan_log.tsv`, `micromonas.tsv` — the runs read, the runs drawn for the
  contig check and the 5 of them that were read, and the alga's genome.
- `data/_listing/capture_words.txt`, `logan_words.txt` — the words the reads
  and the contigs were captured with.
- `data/_listing/fetch_log_*.tsv` — every genome downloaded, with the md5 of
  its sequence file. `stream_log.tsv` — every read file, with its size and
  whether its md5 matched.
- `scripts/hairpin.py`, `inserts.py`, `scan_genomes.py`, `call_loci.py` — the
  main search: hairpins, protein matches on the two sides, and the rule.
- `scripts/build_listing.py`, `outside_listing.py`, `ncbi_listing.py`,
  `make_sets.py`, `pick_runs.py`, `fetch_genomes.py`, `make_queries.py`,
  `join_tables.py` — lists, downloads and the reference proteins.
- `scripts/make_words.py`, `boundaries.py` — windows around each hairpin and
  the DNA-level comparison with other genomes.
- `scripts/split_scan.py`, `split_genes.py` — the search without a hairpin,
  for many genomes and chosen genes, and for one genome and all genes.
- `scripts/planted.py` — the known-answer control.
- `scripts/micromonas_words.py`, `stream_reads.py`, `count_reads.py` — the
  splicing control's words, reading runs on the fly, and counting reads.
- `scripts/alleles.py`, `allele_words.py`, `logan_contigs.py` — the allele
  comparison and the contig check.
- `scripts/test_cc222.py` — 57 unit tests on hand-made sequences: a hairpin
  insert planted in a gene (either strand, frame-shifting or not), a hairpin
  between genes, a gene with no insert, an insert at a contig end, an insert
  of the wrong length, two inserts in one gene, reads with and without the
  insert, and made-up alleles with known changes.
- `scripts/summary.py`, `check_readme.py` — collect the tables in `results/`
  and check this README's numbers against them.
- `second/second.py`, `test_second.py`, `check_batches.py` — the second
  program, its tests, and its check that batch size does not change the
  matches.
- `results/survey.tsv`, `genes.tsv`, `insert_lengths.tsv`, `contig_ends.tsv`,
  `newer_projects.tsv`, `page_listed_genomes.tsv` — the counts of findings
  1–3, 10 and 11. `loci_gtdb.tsv`, `loci_newer.tsv` — every call.
- `results/variants.tsv`, `control_random_places.tsv`,
  `control_planted.tsv`, `control_no_gc_filter.tsv`, `control_outside.tsv`,
  `loci_outside_HIMB59.tsv` — findings 4–7 and 12.
- `results/dna_check.tsv`, `dna_check_each.tsv`, `dna_check_limits.tsv`,
  `dna_found.tsv`, `dna_found_by_gene.tsv` — finding 8. `hairpin_free.tsv`,
  `hairpin_free_pairs.tsv`, `split_genes_GE-M12.tsv` — findings 9 and 11
  (the last is a copy of `data/split/GCA_978020475.1.tsv`).
- `results/second_implementation.tsv`, `batch_check.txt` — finding 13 and the
  `tblastn` setting.
- `results/reads_summary.tsv`, `reads_by_run.tsv`, `reads_by_gene.tsv`,
  `reads_strand.tsv`, `reads_each.tsv`, `splicing_control.tsv`,
  `splicing_strand.tsv` — the RNA findings.
- `results/alleles.tsv`, `alleles_carriers.tsv`, `contig_check.tsv` — the
  selection findings.
