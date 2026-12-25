# Specification of the counting rules (for an independent second program)

This file describes, in prose, what the scripts of this folder compute. A second program was
written from this text alone, by an agent that never saw the scripts, and its output was
compared with theirs call by call (see `results/second_implementation.tsv`).

All positions are 0-based. "Oriented" means: on the strand that encodes the gene in question,
reading 5′ to 3′, so "after" and "downstream" mean larger positions.

## 1. Input

- A listing (tab-separated, header line) with at least the columns `accession` and `species`.
- For each accession one gzipped FASTA file `genomes/<accession>/<something>_genomic.fna.gz`.
  Sequences are upper-cased. A contig name is the header up to the first white space.
- Three Pfam profile files: `pfam/PF01797.hmm` (Y1 transposase), `pfam/PF05419.hmm` (GUN4).
  (`PF00078.hmm` is not needed for the second program.)

## 2. Translation and reading frames

Standard genetic code. A codon with any letter other than A, C, G, T translates to `X`. Stop
codons are TAA, TAG, TGA. Each strand of a contig has three frames (frame f starts at oriented
position f). A "stop-to-stop reading frame" is a maximal run of codons without a stop codon in
one frame; it may begin at the first codon of the frame and may end at the last whole codon of
the frame (then it has no stop codon: it is "open" at that end).

## 3. The 16-letter motif

`TTCCGWTACCTGGCAC` (W = A or T). A copy is any 16-letter window, on either strand, with at
most 2 mismatches (a letter other than A/C/G/T is a mismatch; at the W position C and G are
mismatches). Report every such window.

## 4. GUN4-type gene ends ("loci")

In every frame of both strands, find every match (overlapping matches included) of the protein
pattern

    W x x x [ST] x x x [FY] [GS] [FYLIVW] [STRKNG] x Q        (14 residues)

where `x` is any residue except a stop and except `X`. For a match:

- `sig_start`, `sig_end`: oriented positions of the first letter of its first codon and of the
  letter after its last codon (`sig_end = sig_start + 42`).
- `stop`: oriented position of the first letter of the first stop codon downstream in the same
  frame. If the contig ends first, the locus has no stop and is dropped from everything below.
- `after = stop + 3`.
- **One locus per stop codon.** If several matches (in the same frame) reach the same stop
  codon, only the match with the largest `sig_start` (the one nearest the stop) is a locus.
- The "reading frame of the locus" is the stop-to-stop reading frame that holds the match.
- `gun4_score`: translate the reading frame of the locus (from its first codon to the codon
  before the stop) and search it with PF05419 (see section 5); take the highest domain score, or
  none. The locus is a **GUN4-type gene end** when `gun4_score >= 29.2`.

Only GUN4-type gene ends are used below.

## 5. Profile searches

Use HMMER3 `hmmsearch` (for example through `pyhmmer`) with `Z = 1`, `domZ = 1`, and report
thresholds low enough that every domain scoring at least 8.0 bits is returned (`T = 8`,
`domT = 8`, E-value limits very large). Use the per-domain bit score and the per-domain
alignment coordinates on the profile (`hmm_from`, `hmm_to`, 1-based inclusive) and on the
protein.

## 6. Y1 state of a locus

Take the oriented stretch from `max(0, after - 150)` to `min(contig length, after + 2000)`.
List every stop-to-stop reading frame of at least 25 codons in its six frames (three frames per
strand of this stretch, frames counted from the stretch's own ends). Search their translations
with PF01797. For every domain hit record:

- `strand`: `-` if the frame lies on the strand opposite to the GUN4 gene, `+` otherwise;
- `frame_start`: the smaller oriented position of the reading frame (stop codon excluded), as an
  offset from `after` (for a `-` hit this is the 3′ end of the Y1 reading frame, the end that
  faces the GUN4 gene);
- `score`, `hmm_from`, `hmm_to`;
- `open`: the reading frame touches an end of the stretch without a stop codon (at either end);
- `has_start`: reading the frame on its own strand, at least one codon ATG, GTG or TTG lies at
  or before the first codon of the domain alignment (from the first codon of the reading frame
  through the first aligned codon).

State of the locus, first rule that applies:

1. **intact**: some hit has `strand = -`, `score >= 23.0`, `hmm_to - hmm_from + 1 >= 100`,
   `frame_start <= 500`, `has_start`, and not `open`.
2. **cut**: some hit has `strand = -`, `score >= 23.0`, cover `>= 100`, `frame_start <= 500` and
   is `open`.
3. **remnant**: some other hit has `score >= 15.0` and `frame_start <= 1000` (either strand).
4. **none**.

## 7. Motif and tail of a locus

- `motif` (yes/no): a motif copy (section 3, either strand) whose oriented start lies between
  `after - 16` and `after + 500`, both inclusive. (Oriented start of a copy = the smaller
  oriented position of its 16 letters.)
- `tail` (yes/no): in the oriented stretch from `max(0, after - 80)` to
  `min(contig length, after + 40)`, some position matches `TCTYGC` (Y = C or T), then a gap of
  2, 3, 4 or 5 arbitrary letters, then `AGACTTGT`, with at most 2 mismatches in total over the
  14 fixed letters.

## 8. Windows, haplotypes and comparisons

For a locus, the comparison window is the oriented stretch from `max(0, sig_end - 800)` to
`min(contig length, after + 900)`. Inside it, `S` is the position of `sig_end` and `A` the
position of `after`.

Within one species, loci with the same window sequence and the same `S` and `A` form one
**haplotype**.

Two different haplotypes of a species are compared when they are "laid side by side" as
follows, and at least 600 letters end up in the chosen exact matches.

**Laying side by side.** Take all maximal exact matches of at least 12 letters between the two
windows (a match is a pair of equal substrings; maximal = cannot be extended on its diagonal;
every run of consecutive shared 12-letter words on one diagonal is one match). Choose a chain of
matches, in increasing order in both windows, that maximises the number of matched letters;
when two consecutive chosen matches overlap in either window, the later one is shortened at its
start by the larger of the two overlaps (and must keep at least one letter). The chained span
runs from the start of the first chosen match to the end of the last.

**Events.** Between two consecutive chosen matches lies a stretch `xa` of the first window and
`xb` of the second (one may be empty). It gives one event, except: if `xa` and `xb` have the
same length L > 1, their number of mismatching positions equals their edit distance, and that
number is under L/2, then each mismatching position is its own event of one letter against one
letter. An event has: its start and length in each window, `ed` (edit distance of `xa` and `xb`
with unit costs; equals the longer length when one is empty), `local` (best Smith-Waterman
local alignment score of `xa` against `xb` with match +1, mismatch -1, and -2 per gap letter;
0 when the shorter side has fewer than 4 letters), and `other` (number of letters in `xa` plus
`xb` that are not A, C, G, T).

**Middle.** Start with `[S, A]` in each window. The place of the other window's `S` and `A` is
carried over through the chain (a position inside a chosen match maps to the same offset in the
other window; a position inside an event maps to the event's start when carrying `S` and to its
end when carrying `A`), and the middle is widened to the smaller start and larger end. Then,
repeatedly, any event that overlaps the middle in either window (by at least one letter) but is
not contained in it widens the middle to contain it. Middle events are the events contained in
the middle in both windows.

**Flank differences.** For a pair of boundaries (one position per window) the *left flank* is
the 600 letters before the boundary in each window and the *right flank* the 600 letters after.
A flank is "covered" when the chained span reaches at least 600 letters out in both windows.
Its differences are the sum of `ed` over the events that lie wholly on that side of the
boundary (in both windows) and have at least one letter within the 600 letters in either
window (an empty side counts as lying at its position).

**Candidate.** A middle event with both sides at least 12 letters, `local < 0.5 * (length of the
shorter side)` and `other = 0`.

**Replacement.** A candidate whose own flanks (left flank before its start, right flank after
its end) are both covered and each hold at most 2 differences (the candidate itself not
counted).

**Comparable.** The pair has a replacement, or the flanks around the middle (left flank before
the middle's start, right flank after its end) are both covered and each hold at most 2
differences.

Two loci of different genomes that share one haplotype are a comparable pair without
replacement, provided `S >= 600` and `window length - A >= 600`.

## 9. Species table

Every comparable pair of haplotypes stands for all pairs of loci (one from each haplotype) that
come from two different genomes. Each such locus pair gets a class from the two loci, the first
that applies: `intact` if either is intact; `cut` if either is cut; `remnant` if either is a
remnant; `motif` if either has a motif; else `none`.

For each class: the number of species with at least one comparable locus pair of that class,
and the number of species in which at least one such pair is a replacement.

## 10. Output of the second program

Three tab-separated files with a header line:

- `loci.tsv`: one line per GUN4-type gene end: `accession`, `contig`, `strand` (`+` or `-` on
  the contig), `sig_pos` (position on the contig's forward strand of the boundary where the
  signature starts: for `+` loci the oriented `sig_start`, for `-` loci
  `contig length - sig_start`), `gun4_score` (one decimal), `sig_to_stop` (`stop - sig_end`),
  `y1_state`, `motif` (0/1), `tail` (0/1).
- `pairs.tsv`: one line per comparable pair of loci from different genomes of one species:
  `species`, `accession_a`, `contig_a`, `sig_pos_a`, `accession_b`, `contig_b`, `sig_pos_b`
  (the locus with the smaller `(accession, contig, sig_pos)` first), `class`, `replacement`
  (0/1), and for a replacement the two side lengths of the longest qualifying candidate
  (`letters_a`, `letters_b`, in the order of the two loci).
- `species.tsv`: `class`, `species_with_comparable_pair`, `species_with_replacement`.

## Added after the comparison: two cases this text leaves open

The second program was written from sections 1 to 10 as they stand. Comparing the two programs
on 555 genomes showed two places where the text above can be read two ways. They are recorded
here, not fixed, so that the text is still the one the second program was written from.

- **An insertion at the far edge of a flank.** When one sequence has extra letters inside a
  repeat, the insertion can be placed at more than one position. If the choices straddle the
  last letter of a 600-letter flank, the insertion is inside the flank under one placement and
  outside it under the other. The main scripts keep the placement the chain of exact matches
  gives.
- **A change in the first letter after the stop codon.** The main scripts count it in the flank
  after the gene end. It can also be read as touching the boundary and so belonging to the
  middle.

Both only decide whether a pair without a replacement is "comparable". 25 pairs at two gene
ends are affected; no replacement and no species count is.
