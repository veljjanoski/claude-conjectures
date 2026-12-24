# Specification for an independent second count (Claude Conjecture #228)

Write one self-contained Python 3.12 program, `recount_independent.py`, from
this description alone. Do not read or import any other script in this
folder. The standard library and numpy are allowed. The program is a check on
another program written from the same definitions, so where this text is
precise, follow it to the letter; where it leaves something open, choose the
simplest reading and say so in a comment.

## Inputs

All paths are command-line arguments. Tables are tab-separated with a header.

- `LIST.tsv`: column `accession` lists the genomes to process.
- `DATA_DIR/genomes/<accession>/*_genomic.fna.gz`: exactly one gzipped FASTA
  file per genome. A sequence's name is the header text up to the first
  whitespace. Upper-case the sequence; every letter other than A, C, G, T
  becomes N.
- `DATA_DIR/work/<accession>/genes.tsv.gz`: gzipped table of predicted genes
  with columns `contig`, `gene` (a number, unique within the contig), `begin`,
  `end` (1-based, inclusive, begin < end), `strand` (`+` or `-`),
  `partial_begin`, `partial_end` (0 or 1), `aa`.
- `GENES.tsv`: the copies of "the gene" (a predicted nuclease). Columns used:
  `accession`, `contig`, `gene` (matches `genes.tsv.gz`), `begin`, `end`,
  `strand`, `rule` (one of `strict`, `main`, `loose`). A copy passes the main
  rule when `rule` is `strict` or `main`; it passes the loose rule whatever
  its `rule` is.

## Part 1: repeats

Coordinates below are 0-based, half-open, on the sequence as given.

**Repeat.** For a period p from 2 to 12, a repeat is a maximal stretch
[start, end) in which every letter equals the letter p positions later (that
is, s[i] = s[i+p] for every i from start to end-p-1, and the stretch cannot be
extended at either end). N equals nothing, not even N. The unit is the first p
letters of the stretch. Keep the stretch only if (a) its length is at least 15
and at least 2p, and (b) the unit is primitive, meaning it is not a shorter
word written several times (ACAC is not primitive; a single repeated letter is
not primitive either). Each stretch is therefore reported once, at its
smallest period. Stretches of different periods may overlap; keep them all.

**Class and orientation.** The class of a unit is the alphabetically smallest
word among all rotations of the unit and all rotations of its reverse
complement. The orientation is `+` if that word is a rotation of the unit
itself, `-` if it is a rotation only of the reverse complement, and `b` if it
is both. Example: units GAA, AGA and AAG have class AAG, orientation `+`;
units TTC, TCT and CTT have class AAG, orientation `-`.

**Oriented reading.** For orientation `+` or `b`, the run is s[start:end] and
its 5' flank is the letters just before `start`. For orientation `-`, the run
is the reverse complement of s[start:end] and its 5' flank is the reverse
complement of the letters just after `end`. Use up to 60 flank letters (fewer
at a sequence end).

**Half-site.** A half-site is the word TTGC or TTGA in the oriented reading.
Its gap is the number of letters between the last letter of the word and the
first letter of the run. A negative gap means the word overlaps the start of
the run (gap -2: the word's last two letters are the run's first two). Record
every half-site with a gap from -3 to 8. A half-site that would need letters
beyond the start of the sequence does not exist. "Has a site, gap a to b"
means at least one recorded half-site has a gap in that range (both ends
included). A reading may be limited to the word TTGC.

**Gene distance.** For a repeat and a gene copy on the same contig, with the
copy covering letters begin-1 up to end (0-based, half-open): the distance is
0 if they overlap; otherwise the number of letters strictly between them (a
repeat ending exactly where the copy begins has distance 0). For every repeat
find the smallest distance to a copy passing the main rule (`distance_main`),
and separately to a copy with rule `strict`, and to any copy at all (loose
rule). No copy on the contig means no distance.

**Coding status** (for the oriented reading). Take the run plus 7 letters on
its 5' side: for orientation `+` or `b` that is [start-7, end), for `-` it is
[start, end+7). The status is `noncoding` if no predicted gene of that contig
overlaps this region, `coding` if at least one predicted gene contains the
whole region, and `partial` otherwise.

## Part 2: the counts

Genome groups, for a given rule R (main, strict or loose): a genome is a
**gene** genome if it has at least one copy passing R; a **control** genome if
it has no copy at all in `GENES.tsv`; a **fragment** genome otherwise.

A *target repeat* is a repeat of class AAG or AAGC. For each of the readings
below, count over target repeats of at least the minimum length:

- `gene_genomes`, `control_genomes`, `fragment_genomes`
- near repeats: target repeats in gene genomes whose distance under rule R is
  at most `near`; `near_repeats`, `near_repeats_with_site`, and the number of
  gene genomes having at least one (`gene_genomes_with_near_repeat`)
- far repeats: the other target repeats in gene genomes (larger distance, or
  no copy on the contig); `far_repeats`, `far_repeats_with_site`
- `control_repeats`, `control_repeats_with_site`, and
  `control_genomes_with_repeat`

Readings (name: rule, near, minimum length, gap range, words):

| name | rule | near | min length | gap | words |
|---|---|---|---|---|---|
| main | main | 5000 | 20 | 0 to 3 | TTGC, TTGA |
| rule strict | strict | 5000 | 20 | 0 to 3 | both |
| rule loose | loose | 5000 | 20 | 0 to 3 | both |
| near 3 kb | main | 3000 | 20 | 0 to 3 | both |
| near 8 kb | main | 8000 | 20 | 0 to 3 | both |
| near 10 kb | main | 10000 | 20 | 0 to 3 | both |
| length 15+ | main | 5000 | 15 | 0 to 3 | both |
| length 25+ | main | 5000 | 25 | 0 to 3 | both |
| gap 0-1 | main | 5000 | 20 | 0 to 1 | both |
| gap -2 to 3 | main | 5000 | 20 | -2 to 3 | both |
| gap 0-8 | main | 5000 | 20 | 0 to 8 | both |
| gap -3 to 8 | main | 5000 | 20 | -3 to 8 | both |
| TTGC only | main | 5000 | 20 | 0 to 3 | TTGC |

Also, for the main reading only:

- the near, far and control repeats split by coding status (`coding`,
  `partial`, `noncoding`) and by class: count and count with a site;
- for repeats of every *other* class (not AAG, not AAGC) of length 20 or more:
  per genome group, the count and the count with a site (gap 0 to 3).

## Part 3: the codon before the alanine

For every target repeat of class AAG, length at least 20, in a gene genome
(main rule), with `distance_main` at most 3000, coding status `coding`, lying
inside a predicted gene that is complete (both partial flags 0, length a
multiple of 3) and whose coding strand is the strand of the oriented reading
(the gene's strand equals the repeat's orientation):

Read the gene from its first letter in codons (reverse-complement it first
when the gene is on the `-` strand). If several genes contain the region, use
the one that shares the most letters with the run. Find the first codon that
lies entirely inside the run and is GAA. If there is one, and the codon before
it encodes alanine (GCN), call the codon before *that* the "codon before the
alanine". Report: how many such repeats there are, in how many of them the
codon before the alanine ends in TT, and, pooled over these genes, how many of
the other codons for the same amino acid (same gene, every position except
that one; standard bacterial code) end in TT, out of how many.

## Part 4: copies in other genomes of the species

Inputs: `STRAINS.tsv` (columns `accession`, `representative`, `role`), whose
genomes are stored like the others.

A locus is a repeat of a representative genome. Loci to follow:
- representative with role `gene`: every repeat (any class, length 15+) with
  `distance_main` at most 10000, and every target repeat of the genome;
- representative with role `control`: every target repeat (15+).

Skip a locus unless 150 letters are available on each side of the repeat in
the representative, without N. Call them L (before) and R (after).

A copy of the locus in another genome is a place, on either strand of any of
its sequences, where a 150-letter stretch L' is followed, after a gap of 0 to
1500 letters, by a 150-letter stretch R', such that the number of positions at
which L' differs from L plus the number at which R' differs from R is at most
30 (no insertions or deletions; an N counts as a difference). Candidate places
are found through exact 20-letter seeds: a place is considered only if at
least one of the four words L[130:150], L[95:115], L[55:75], L[10:30] occurs
in L' at the same offset, and at least one of the four words R[0:20],
R[35:55], R[75:95], R[120:140] occurs in R' at the same offset. Among all
places within the limit, take the one with the fewest differences (the first
found if tied) and record how many places were within the limit. The copy's
repeat is everything between L' and R'. It is *pure* if it is at least one
period long, has the reference's period throughout (letter i equals letter
i+p), contains no N, and its first p letters have the reference's class.

The representative's own repeat counts as a copy (pure, one place).

A *pair* is two copies of the same locus in two different genomes, both pure
and both with exactly one place. Its flank mismatches are the differences
between the two copies' own L' stretches plus those between their R'
stretches; it *differs* if the two repeats have different lengths; its mean
length is the mean of the two lengths.

Kinds of locus: `control` if the representative's role is control; otherwise
`near, half-site` if `distance_main` is at most 10000 and the repeat is a
target repeat with a site (gap 0 to 3); `near, other` if `distance_main` is at
most 10000 otherwise; `far` for the rest.

Report, for each kind and for each mismatch band (0; 1 to 3; 1 to 9; 10 to
30), over pairs with mean length at least 18: the number of pairs, the number
that differ, and the number of loci with at least one such pair.

## Output

Print every count as a line `name<TAB>value`, with names built from the terms
above, to standard output, and also write a table of every target repeat (one
row: accession, contig, start, end, length, unit, class, orientation, the
half-sites as `gap:word` joined by commas, the three distances, coding status)
to the path given as the last argument, so that the two programs can be
compared repeat by repeat. Add a `selftest` mode with a few hand-made
sequences.

Process genomes in parallel (at most 6 worker processes).
