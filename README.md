# Independent re-runs of Claude Conjectures

Independent computational checks of entries in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog of untested
biology hypotheses. Each one re-runs the published analysis from public data
and reports what reproduces and what does not.

This repository is not affiliated with Anthropic. I am a software engineer,
not a biologist: the counts are reproducible, the interpretation is for people
who know the biology.

| Conjecture | Claim | Result | Folder |
|---|---|---|---|
| [#153](https://conjectures.claude.com/genome-gazing/153) | A diatom genome lost TA dinucleotides across two-fifths of its length | Headline reproduces (35.6% vs 36%); the scar is also CG-depleted | [cc153/](cc153/) |
| [#266](https://conjectures.claude.com/genome-gazing/266) | Spacers between divergent bacterial genes change length by whole turns of the DNA helix | Pattern found again in 10,717 sister-species pairs; the page's three criteria are met; the excess is 0.13 against the page's 0.18–0.20 | [cc266/](cc266/) |
| [#237](https://conjectures.claude.com/genome-gazing/237) | A 21–22 bp DNA periodicity in some Bacteroidales may be maintained by weak selection or gene conversion | The scan broadly reproduces (423 genomes against 358, same two groups). The more common letter fits the pattern slightly more often than not in all 17 species; the slope is 0.42 on the page's literal wording and 0.70 frequency-weighted, against the page's 0.61, whose scale is not defined. The page's test against simple decay, with related species, also reproduces in direction: new letters that improve the fit are more common than ones that worsen it in all 8 species (slope 1.51 against the page's 1.31, control flat). In a control, wrongly identified old letters make a clearly smaller signal than the real one pooled, but in about half of the single species the two cannot be told apart. Whether the cause is selection is not settled | [cc237/](cc237/) |
| [#143](https://conjectures.claude.com/genome-gazing/143) | Many Asgard archaea encode a permuted 5S rRNA that may be circularized after transcription | Both parts that were re-run reproduce. A permuted 5S gene is found in 245 of 367 Asgard genomes with a 5S gene (page: 235 of 347) and in 1 of 3,242 other archaea (page: 0 of 3,198); that one is most likely a gene cut off at a contig end. In the two culture RNA runs all four permuted 5S RNAs have reads that run from the gene's end into its own start (circles of 112–114 letters), the page's three-site test calls a circle for the same three RNAs, and the control RNAs are not joined, except SC1's SRP RNA candidate, which the page also reports. With my profile the page's rule as worded also calls two ordinary genes in a row permuted, so a guard was added; the Asgard count depends on the profile (142 to 245); and outside Asgard the search would mostly miss a gene whose break lies at position 65 or later. The page's evidence from public sequencing runs was not re-run | [cc143/](cc143/) |
| [#228](https://conjectures.claude.com/genome-gazing/228) | A GIY-YIG nuclease with a sigma-54-like domain may promote length changes in bacterial simple sequence repeats | The observations reproduce: a TTGC/TTGA half-site precedes 197 of 222 AAG/AAGC repeats near the gene (page: 177 of 181) and 17 of 203 in relatives without it (page: 25 of 138); the page's group and codon tests reproduce too. Whether the nuclease promotes length changes stays open, as on the page: same direction, but too few loci here to test it | [cc228/](cc228/) |
| [#222](https://conjectures.claude.com/genome-gazing/222) | Ribosomes may bypass hairpin inserts that interrupt conserved genes in a few marine SAR11 bacteria | The bypass idea itself cannot be tested by counting and was not tested. The genome search reproduces: 57 inserts in 48 of 1,303 GTDB representative genomes (page: at least 55 in 48 of 1,251), with a G-C cut-off of my own; 42 of the page's 49 listed genomes are called; 69 of 71 inserts break the reading frame, all in one stretch of the chromosome; at random places the same search gives almost only in-frame length differences. In newer genomes 1.2% carry a frame-breaking insert (page: 1.6%). No insert is found in the transiently cultured strain the page names. In the one RNA study read (18 of the page's 105 runs) all 319 closely matching reads keep the insert; the comparison with DNA could not be repeated. The selection analysis was not re-run as on the page; a smaller comparison on genome assemblies points the same way, more weakly | [cc222/](cc222/) |
| [#225](https://conjectures.claude.com/genome-gazing/225) | Resolvases, known for separating fused DNA circles, may also assemble gene cassette arrays in flavobacteria | Whether resolvases build the arrays cannot be tested by counting and was not tested. Most shares that were re-run come out close to the page's. The repeat forms 1,375 arrays in 732 of 6,244 genomes (page: 881 in 469 of 5,463; the page's genome list is not published and mine is larger), and near the genes of four array-linked groups 1,101 repeats lie after the gene on its strand against 26 elsewhere (page: 615 against 16). The page says part of that bias is built in by how the groups were chosen; in a count that chooses no group, an intact small serine recombinase gene of any group lies only before the first repeat at 171 of 712 arrays and only after the last at 1. 661 of 863 arrays with 10 kb of sequence before them have no intact gene of those groups there (page: 476 of 618). A look-alike of the group's own repeat lies just before the gene at 228 of 262 marine loci (page: 88%) and in one of the two *Chryseobacterium* groups. For marine repeats in arrays, copies of a cassette beside different neighbours are 33.9% identical before the repeat and 86.2% after it (page: 33–35% and 85–87%); for both variants with one genome per species I get 44.1% and 81.4% against the page's 27% and 66–75%. The page's evidence from raw sequencing reads was not re-run | [cc225/](cc225/) |

## Layout

One folder per conjecture, named `cc<number>`. Each has its own README with
findings, limitations and exact commands to reproduce, plus:

- `scripts/` — the analysis code
- `results/` — the output tables
- `data/_listing/` — the listing that defines which public inputs were used

Downloaded genomes are not stored here; each folder's scripts fetch them.

The analyses were scripted with AI assistance (Claude Code).

Author: Daniel Veljjanoski. Code and result tables are released under the
[MIT License](LICENSE). The genome assemblies are NCBI's and are not included.
