# Second implementation: what to count, in prose

This text was given to a second programmer (an AI agent) who wrote
`recount.py` from it **without seeing any other script in this folder**. The
method is different on purpose: if both programs give the same counts, an
error in the bookkeeping of one of them is unlikely to be behind the result.

Only the Python standard library and `pyhmmer` (0.12.x) may be used.

## Background in four sentences

5S rRNA is a small RNA of about 120 letters. A *profile* is a statistical
description of what a 5S gene looks like at each of its 120 positions; a
search tool (`nhmmer`, used through `pyhmmer`) finds stretches of a genome
that fit the profile and reports, for each *hit*, a score in bits, an E-value
and which profile positions the hit is lined up with. In an *ordinary* gene
the positions run 1 to 120. In a *permuted* gene the later part comes first:
the gene starts at some position p (often near 47), runs to 120, and then
continues with positions 1 to p-1.

## Part A: one call per genome

Command:

    python -I recount.py genomes LIST.tsv DATA_DIR PROFILE.hmm OUT.tsv [WORKERS]

* `LIST.tsv`: tab-separated with a header; the column `accession` names the
  genomes. An accession may be listed twice; use it once.
* The genome of accession X is the single file matching
  `DATA_DIR/genomes/X/*_genomic.fna.gz` (gzipped FASTA, several contigs).
  If there is none, skip the accession.
* `PROFILE.hmm`: a HMMER3 profile with 120 positions (one copy of 5S).
* WORKERS: number of processes, default 2, never more than 6.

Treat letters other than A, C, G, T as N, and upper-case everything. Search
both strands. Search each genome on its own, so that E-values are relative to
that genome's size.

### Method: rotate and search again

1. Search the genome with the profile, default settings. Every hit with
   E-value at most 0.05 is an *anchor*. A genome without an anchor is
   `not_detected`.
2. Look at each anchor in the orientation of the gene (reverse-complement
   hits on the minus strand, so that profile positions rise from left to
   right). Let `first` and `last` be the first and last profile position the
   anchor is lined up with.
3. An anchor may be only one part of a permuted gene. Test both ways:
   * **Late start** (`first` > 12): the missing start of the 5S sequence
     (positions 1 to first-1) would lie directly *after* the anchor in a
     permuted gene. For n from max(4, first-1-8) to first-1+8, take the n
     letters that follow the anchor in the genome and put them *in front of*
     the anchor's letters. Search each such rotated sequence with the profile
     (it is a short sequence; make sure short weak pieces are not filtered
     away, for example by switching the speed filters off and by fixing the
     database size).
   * **Early end** (`last` < 109): the missing end (positions last+1 to 120)
     would lie directly *before* the anchor. For n from max(4, 120-last-8) to
     120-last+8, take the n letters before the anchor and put them *behind*
     the anchor's letters. Search as above.
   Fewer letters are available near a contig end; use what there is.
4. A rotated sequence *supports a permuted gene* when its best hit is one
   single alignment in which
   * the letters that were moved line up with at least 8 profile positions
     and the anchor's own letters line up with at least 8,
   * the genome's first piece (the 3' part of the RNA: the anchor in the
     late-start case, the moved letters in the early-end case) lines up with
     at least 40 profile positions,
   * the genome's second piece (the 5' part of the RNA) lines up with at
     least 8 of the profile positions 1 to 19,
   * the score is at least 25 bits and at least 3 bits above the anchor's own
     score in the genome search.
   Take the best-scoring supported rotation as the *permuted locus*; its
   place in the genome is the anchor plus the n letters used.
5. **Guard against two ordinary genes in a row.** Do not call a permuted
   locus when
   * the anchor itself already lines up with at least 8 of the positions
     1 to 19 in the late-start case (then it has its own start), or
   * the letters used for the rotation belong to another anchor that covers
     at least 80% as many profile positions as the tested anchor and repeats
     at least 80% of the tested anchor's positions (a second complete gene
     next door).
6. Anchors that overlap a permuted locus on the same strand belong to it and
   are not counted again. Every other anchor is an *ordinary locus*.
7. Genome call: `permuted` (at least one permuted locus, no ordinary locus),
   `both` (at least one of each), `ordinary` (only ordinary loci),
   `not_detected`.

Output `OUT.tsv`, tab-separated with header:
`accession, call, anchors, permuted_loci, ordinary_loci, best_bits,
break_position` where `break_position` is the profile position at which the
best permuted locus begins in the genome (empty if none), and a second file
`OUT.tsv` with `.loci.tsv` in place of `.tsv` listing every locus: `accession,
contig, strand, start, end (0-based, end not included, on the plus strand),
kind (permuted or ordinary), bits, first, last, moved_letters`.

Known difference from the first program, accepted: a permuted gene whose
break lies within about 12 positions of either end of the 5S sequence leaves
a moved piece too short to be recognised.

## Part B: junction words in RNA reads

Command:

    python -I recount.py junctions KEPT.fastq.gz TARGETS.tsv DATA_DIR OUT.tsv

* `KEPT.fastq.gz`: gzipped FASTQ of read pairs, interleaved (read 1 then
  read 2 of the same pair, four lines each). The first word of each header
  after `@` is the pair's number in the original run.
* `TARGETS.tsv`: tab-separated with header `name, kind, accession, contig,
  region_start, region_end, gene_start, gene_end, strand, source`.
  Coordinates are 0-based, end not included, on the plus strand of the
  contig. `strand` is the strand the RNA is read from. Genome files as in
  part A.

For a target, the *RNA-sense sequence* is the contig sequence if strand is
`+`, else its reverse complement; positions below are counted along the RNA,
5' to 3'. The *gene end* is the position just after the last letter of the
gene, the *gene start* is its first letter.

A *junction word* for a pair (d, a) is the 15 letters that end just before
position d followed by the 15 letters that begin at position a: a read that
contains this 30-letter word runs along the RNA up to d and continues at a.

1. **End-to-start junctions.** For each target, form the words for every d
   within 15 letters of the gene end (both directions) and every a within 15
   letters of the gene start (both directions). If two pairs (d, a) give the
   same word, keep one entry and name it by the smallest d. Drop a word that
   also occurs in the RNA-sense sequence of the target's region, or its
   reverse complement (it could come from an unjoined RNA).
2. **Gene-to-next-gene junctions.** For two 5S targets on the same contig
   and strand whose genes lie within 500 letters, also form the words that
   join the end of the first gene to the start of the second (same windows).
   Name these `kind = next_gene`. Also the end of the second to the start of
   the first, `kind = previous_gene`.
3. Count, for every word, the reads that contain it or its reverse
   complement (each read of a pair counts by itself), and the number of
   pairs with at least one such read. Count separately the reads in which
   the word appears as written in read 2 or reverse-complemented in read 1
   (`sense`) and the others (`antisense`).

Output `OUT.tsv`: `target, kind (own_start, next_gene, previous_gene), d, a,
length (d - a for own_start), word, reads, pairs, sense_reads,
antisense_reads`, one row per word with at least one read, sorted by target
and falling read count. d and a are given along the RNA-sense sequence,
counted from the first letter of the target's *region* (so the gene start is
`gene_start - region_start` for a plus-strand target and `region_end -
gene_end` for a minus-strand target).

## What to hand back

`recount.py` and a short `test_recount.py` (unittest) that checks at least:
an ordinary gene made from the profile's consensus is `ordinary`; the same
gene rotated at positions 30, 47 and 65 is `permuted` on either strand; two
ordinary genes directly after each other are not `permuted`; a junction word
is counted in a synthetic read on either strand and is not counted when the
read simply runs through the gene.
