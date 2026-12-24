# The insert rule, in words

This is the rule that `scripts/` implements, written so that it can be
implemented again without reading that code (`second/` is such a second
implementation). Positions are counted from 1 unless stated.

## Input

- A list of genomes. Each genome is a gzipped FASTA file of contigs. Letters
  are read in upper case. A letter other than A, C, G, T pairs with nothing.
- The proteins of the reference strain, one FASTA file.
- NCBI `tblastn`.

## Step 1: hairpins

Two letters *pair* when they are A and T, or C and G (either order).

On one contig, take two positions `a < b`. They are the outer pair of a *run*
of length `r` when letters `a+k` and `b-k` pair for every `k = 0 .. r-1`, with
`a + r - 1 < b - (r - 1)` (the two arms do not meet or cross), and the run
cannot be made longer at either end: letters `a-1` and `b+1` do not pair (or
one of them is off the contig), and letters `a+r` and `b-r` do not pair (or
would meet or cross).

A run gives at most one hairpin:

1. `span = b - a + 1`. The *stem* is `s = min(r, floor((span - 3) / 2))`, so
   that at least 3 letters in the middle stay unpaired.
2. If `s < 9`, there is no hairpin.
3. If `span > 60`, drop `t = ceil((span - 60) / 2)` pairs from the outside:
   `a` becomes `a + t`, `b` becomes `b - t`, `s` becomes `s - t`. If now
   `s < 9`, there is no hairpin.
4. The hairpin is the stretch `a .. b`. Its stem has `s` pairs, the outermost
   `s` pairs counted from `(a, b)` inward. `gc` is the number of those `s`
   pairs that are C-G or G-C.

Keep a hairpin when `s >= 9` and `gc >= 0.5 * s`. The same stretch found twice
counts once.

## Step 2: flanks

For a hairpin `a .. b`, the *left flank* is the 600 contig letters just before
`a`, and the *right flank* the 600 letters just after `b` (fewer at a contig
end). A flank shorter than 3 letters is not searched.

## Step 3: protein search

Run `tblastn` with the reference proteins as queries and the flanks as
subjects (`-subject`), genetic code 11 (`-db_gencode 11`),
`-max_target_seqs 1000000`, and a fixed search-space size,
`-searchsp 1000000`. Everything else is left at its default (in particular
the E-value limit of 10). Tabular output with the columns
`qseqid sseqid bitscore qstart qend sstart send`.

The fixed search space matters. Without it, tblastn sizes the search space by
all the flanks given in one run, and the weakest hits it reports change with
how many flanks are searched together. With it, the hits of a flank do not
depend on the other flanks in the run, so flanks may be searched in batches
of any size.

A hit has: the protein, the bit score, the first and last protein position
(`qstart`, `qend`), and the first and last flank letter it covers. It is on
the `+` strand when `sstart <= send`, otherwise on the `-` strand. Turn the
flank positions into contig positions; `left end` and `right end` of a hit
below are the smallest and largest contig position it covers.

## Step 4: pairs

For one hairpin, a hit `L` in the left flank and a hit `R` in the right flank
form a *pair* when they are hits of the same protein, on the same strand, and
in the order of the protein:

- `+` strand: `R.qstart > L.qstart` and `R.qend > L.qend`;
- `-` strand: `L.qstart > R.qstart` and `L.qend > R.qend`.

For a pair:

- `gap_dna` = number of contig letters strictly between the right end of `L`
  and the left end of `R` (this stretch contains the hairpin);
- `gap_aa` = number of protein positions strictly between the two hits:
  `R.qstart - L.qend - 1` on the `+` strand, `L.qstart - R.qend - 1` on the
  `-` strand (negative when the two hits overlap in the protein);
- `insert = gap_dna - 3 * gap_aa`: the DNA between the hits that the protein
  does not account for.

## Step 5: insert loci

A pair *qualifies* when both hits score at least 20 bits, `38 <= insert <= 60`
and `-10 <= gap_aa <= 10`.

A hairpin with at least one qualifying pair is a candidate. Its *best pair* is
the qualifying pair with the largest sum of the two bit scores (if tied, the
one whose left hit ends furthest left).

Candidates of one genome are then taken in this order: longer stem first,
then larger bit-score sum of the best pair, then contig name, then position.
A candidate is kept unless an already kept candidate lies on the same contig,
has a best pair to the same protein, and the two stretches "right end of `L`
.. left end of `R`" share at least one position. Every kept candidate is one
*insert*.

## Step 6: effect on the reading frame

For an insert with best pair `(L, R)`:

- `shift` when `insert` is not a multiple of 3;
- otherwise take the contig letters strictly between the two hits (reverse
  complement them on the `-` strand) and translate them in threes with the
  bacterial code; `stop` when a stop codon (TAA, TAG, TGA) appears, else
  `open`.

An insert *breaks the frame* when it is `shift` or `stop`.

## Output

One line per insert: genome, contig, hairpin start and end, stem, gc,
protein, strand, insert, the two bit scores, `gap_aa`, frame label. And the
totals: inserts and genomes with at least one insert, over all genomes and
over the species representatives, with and without the `open` ones.
