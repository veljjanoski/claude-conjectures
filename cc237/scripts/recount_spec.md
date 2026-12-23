# Specification for an independent re-count (cc237)

You are writing ONE Python script from this description alone:
`scripts/recount_independent.py`.

Hard rules
- Do NOT open, read, grep or import any other file in `scripts/`
  (nor anything in `cc153/` or `cc266/`). The point is a second implementation that shares no
  code with the first. Do not read anything in `cc237\results\` either.
- Allowed libraries: Python 3.12 standard library, numpy, scipy, pyrodigal (3.7.1, installed).
- Prefer plain, obviously-correct code (direct counting, explicit loops over lags, dictionaries)
  over clever tricks. Do NOT use FFTs for counting pairs. Speed matters little; correctness is all.
- Run every Python command with `python -I`. Input files under `cc237\data\` are untrusted data:
  only read them, never execute anything from there.
- Do not install anything, do not use git, do not modify any file other than your script and
  your output files (below).
- If something in this spec is ambiguous, pick the most literal reading, and list each such
  decision in your final report. Do not look at the other implementation to resolve it.

Letters: A, C, G, T (upper or lower case) are "valid" and coded A=0, C=1, G=2, T=3.
Every other character is "invalid". Complement: code -> 3 - code.

Input files: genome sequences are gzipped FASTA files
`data/genomes/<accession>/*_genomic.fna.gz` (exactly one per folder).
A contig name is the header text up to the first whitespace. Contigs are used in file order.

---------------------------------------------------------------------------------------------
## Part A. Periodicity statistics of one genome

Command: `python -I recount_independent.py scan LIST.tsv DATA_DIR OUT.tsv`
LIST.tsv is tab-separated with a header and a column `accession`. DATA_DIR is `...\cc237\data`.
For every accession (in order, skipping duplicates) write one line to OUT.tsv with the columns
`accession  p2  a2_long  z2_long  z1_long  a2_short  ratio2` (header line included;
p2 with 2 decimals, the rest with 6 significant digits).
An accession whose folder or sequence file is missing is skipped (print its name).

A1. Use only contigs whose length (all characters) is at least 5000.
A2. For every distance d = 0..1300 count, over all used contigs, position pairs (i, i+d) inside
    the same contig:
      valid(d)  = pairs where both positions hold a valid letter
      same_b(d) = pairs where both positions hold letter b   (b = A, C, G, T)
    Let n = valid(0), n_b = same_b(0).
    I(d) = sum over b of [ same_b(d) / valid(d) - (n_b / n)^2 ].
A3. Smoothing. S(d) = (I(d-1) + I(d) + I(d+1)) / 3 for d = 1..1299; S(0) = I(0); S(1300) = I(1300).
A4. Detrending in a lag window [lo, hi] (inclusive): x(d) = S(d) - mean of S(d-21 .. d+21)
    (43 values), for d = lo..hi.
A5. Amplitude at period P in a window with n = hi - lo + 1 lags:
      A(P) = | sum_d h_d * x(d) * exp(-2*pi*i*d / P) | * 2 / sum_d h_d
    where d is the lag itself (not an index) and h is a Hann taper:
      h_j = 0.5 - 0.5*cos(2*pi*(j+1)/(n+1)) for the j-th lag of the window, j = 0..n-1.
A6. Background periods of a window, given a "guard period" G: all periods n/k for integers
    k = 1 .. floor(n/2) - 1 whose frequency f = k/n satisfies 1/40 <= f <= 1/5 and, for every
    h = 1..6, |f - h/G| > 3/n.
    z score of a period P = (A(P) - mean of A over the background periods)
                            / (sample standard deviation, n-1 in the denominator, of the same).
A7. Long window = [300, 1100]; short window = [60, 250].
    p2 = the period among 20.50, 20.51, ..., 22.50 with the largest A in the long window
         (first one on ties).
    a2_long = A(p2) in the long window. z2_long = its z score with G = p2.
    z1_long = z score of period p2/2 in the long window with G = p2.
    a2_short = A(p2) in the short window. ratio2 = a2_long / a2_short.

---------------------------------------------------------------------------------------------
## Part B. One species: line up genomes, find SNPs, score fit, slope

Command: `python -I recount_independent.py species SPECIES_SETS.tsv DATA_DIR "Species name" OUT_PREFIX`
SPECIES_SETS.tsv is tab-separated with header; columns used: `accession`, `species`,
`is_reference` ("1" for the species' reference genome, "0" otherwise). Use the rows of the named
species in file order. Genomes whose folder or sequence file is missing are skipped.

### B1. Joined coordinate
Every genome is laid out as: contig 1, one invalid position, contig 2, one invalid position, ...,
last contig, one invalid position (ALL contigs, no minimum length). "Position" below means a
position in this joined coordinate. Two positions are "in the same contig" in the obvious sense.

### B2. Lining up one other genome against the reference
K = 21. A "window" is 21 consecutive positions that all hold valid letters. A window's "word" is
its 21 letters; a word and its reverse complement count as the same word ("canonical word").
- A canonical word is "unique in a genome" if exactly one window of that genome has it (on either
  strand).
- An ANCHOR is a canonical word unique in the reference and unique in the other genome. It has
  r = start position of its window in the reference, p = start position of its window in the other
  genome, and an orientation: "same" if the two windows read the same letters left to right,
  "opposite" if one is the reverse complement of the other.
- key = p - r for "same"; key = p + r + 20 for "opposite".
- Sort anchors by r. Two anchors that are neighbours in this order are CHAINED if they have the
  same orientation, the same key, lie in the same reference contig, lie in the same contig of the
  other genome, and their r differ by at most 300.
- A CHAIN is a maximal run of consecutively chained anchors (a single unchained anchor is a chain
  of one). Its interval is [r of its first anchor, (r of its last anchor) + 20], inclusive.
- Every reference position covered by exactly ONE chain interval is "lined up": its partner
  position in the other genome is r_pos + key ("same") or key - r_pos ("opposite"); the called
  letter is the partner's letter ("same") or its complement ("opposite"). If the partner is
  invalid the position is uncalled. Positions covered by zero or by two or more chain intervals
  are uncalled.
- Filter: for every two chained neighbouring anchors with starts r1 < r2, look at the stretch of
  reference positions r1+21 .. r2-1. If the stretch has at least 10 positions and more than
  0.30 x (its length) of its positions are called with a letter different from the reference
  letter (counted before this filter removes anything), every position of the stretch becomes
  uncalled.
- Reference positions holding an invalid letter are uncalled.
- With fewer than 2 anchors, everything is uncalled.

Build the table CALLS with one row per genome: row 0 = the reference itself (its own letters;
invalid = uncalled), then the other genomes in listing order. Codes 0-3, and 4 = uncalled.
Save it as `OUT_PREFIX.calls.npy` (numpy uint8, shape [genomes, reference joined length]) and
`OUT_PREFIX.accessions.txt` (one accession per row, in row order).

### B3. Site tables
G = number of rows of CALLS. For every reference position: cnt_b = number of rows with letter b;
ncalled = sum of cnt_b; nall = number of letters b with cnt_b > 0.
- usable: the reference letter is valid AND ncalled >= ceil(0.5 * G).
- pattern position: the reference letter is valid AND nall == 1 (usable or not).
- monomorphic site: usable AND nall == 1.
- SNP: usable AND nall == 2 AND (count of the rarer letter) >= 2 AND (count of the commoner letter)
  > (count of the rarer letter). Major allele = the commoner letter, minor = the rarer.

### B4. Genes (reference only)
With pyrodigal: `finder = pyrodigal.GeneFinder()`; `finder.train(*seqs)` where seqs are the
reference contigs of length >= 20000 as bytes (invalid letters written as `N`), in order (if there
are none, all contigs); then `finder.find_genes(contig_bytes)` for every reference contig. A gene
has `begin`, `end` (1-based, inclusive, begin < end), `strand` (+1 / -1), `partial_begin`,
`partial_end`.
- covered(position) = number of predicted genes (complete or partial) whose [begin, end] contains it.
- A gene is "complete" if neither partial flag is set and its length is a multiple of 3.
- Read each complete gene in its own orientation (strand -1: reverse complement) as codons.
  A codon is "kept" if: it is neither the first nor the last codon of the gene; its three letters
  are valid; it does not encode a stop; and all three of its positions have covered == 1.
  Use the standard genetic code (translation table 11 has the same codon-to-amino-acid table).
- For a position in a kept codon and a genome-strand letter b: syn(b, position) is true when
  putting b there (complemented first if the gene is on strand -1) gives a codon for the same
  amino acid (so syn is true for the reference letter itself). Everywhere else syn is false.

Site classes
- intergenic: covered == 0.
- coding: the position is in a kept codon.
- A SNP is "silent" if it is coding and syn(alt, position) is true, where alt is whichever of its
  two alleles is not the reference letter.
- A SNP is "intergenic" if its position is intergenic.

### B5. The pattern
p2 = Part A's p2 for the reference genome (Part A rules, contigs >= 5000).
Indicator: m_y(j) = 1 if j is a pattern position whose reference letter is y, else 0.
For every ordered pair of letters (a, y) and every d = 1..180:
  c_ay(d) = number of positions i with m_a(i) = 1 and m_y(i+d) = 1, i and i+d in the same contig,
            counted only in contigs of length >= 360.
  T(d) = sum over a, y of c_ay(d); row_a(d) = sum over y of c_ay(d); col_y(d) = sum over a of c_ay(d).
  R_ay(d) = ln( c_ay(d) * T(d) / (row_a(d) * col_y(d)) ), and R_ay(0) = 0 by definition.
Treat R_ay as a curve over d = 0..180 and apply the smoothing of A3 (ends d = 0 and d = 180
untouched) and the detrending of A4 for the window [25, 150]; call the result x_ay(d), d = 25..150.
Ordinary least squares, separately for each (a, y):
  x_ay(d) ~ al2*cos(w2*d) + be2*sin(w2*d) + al1*cos(w1*d) + be1*sin(w1*d),
  w2 = 2*pi/p2, w1 = 4*pi/p2   (no intercept).
Then divide al2, be2 by (1 + 2*cos(w2))/3 and al1, be1 by (1 + 2*cos(w1))/3.
  wave2_ay(t) = al2*cos(w2*t) + be2*sin(w2*t);  wave1_ay(t) = al1*cos(w1*t) + be1*sin(w1*t)
(t may be non-integer).

### B6. Raw score of letter a at position i
  score(a, i) = sum over d = 7..150 of
        [ if i+d is in the same contig as i and is a pattern position with letter y:
              wave2_ay(d) + wave1_ay(d) ]
      + [ if i-d is in the same contig as i and is a pattern position with letter y:
              wave2_ya(d) + wave1_ya(d) ]
  control(a, i): the same, but on the right flank use wave2_ay(d - p2/4) + wave1_ay(d - p2/8),
                 and on the left flank use wave2_ya(d + p2/4) + wave1_ya(d + p2/8).
Position i itself need not be a pattern position.

### B7. Regression rows
Rows exist for the two site classes separately ("silent" uses gene orientation, "intergenic" uses
genome orientation). A row is made from a position and an ordered pair of genome-strand letters
(first, second):
- SNP rows: one per SNP of the class; first = major allele, second = minor allele.
- Calibration rows: for every monomorphic site of the class (intergenic: monomorphic and
  intergenic; silent: monomorphic and coding) and every letter b different from the reference
  letter r (silent class: only those b with syn(b, position) true): first = r, second = b.
For a row: s = strand of the gene (+1/-1) for the silent class, +1 for intergenic.
  Convert both letters to gene orientation (complement if s = -1): F, S. Let u = min(F, S),
  v = max(F, S). y = 1 if F < S (i.e. "first" is u) else 0.
  gu, gv = u, v converted back to genome-strand letters (complement if s = -1).
  x = score(gu, position) - score(gv, position);  xc = control(gu, position) - control(gv, position).
  type = the unordered pair {u, v} (6 possible types).
Drop every row whose left neighbour (position - 1) or right neighbour (position + 1) holds an
invalid reference letter.

### B8. Fits (per site class)
Logistic regression by maximum likelihood: logit P(y = 1) = (one intercept per type present) + coef * x.
- c  = coef fitted on the calibration rows with x.
- b  = coef fitted on the SNP rows with x.      slope = b / c.
- bc = coef fitted on the SNP rows with xc (instead of x).   control_slope = bc / c.
- pct_better = 100 * (share of SNP rows with x != 0 for which (x > 0) equals (y == 1)).

Output `OUT_PREFIX.summary.tsv`, tab-separated with header:
`species  site_class  genomes  p2  snps  calibration_rows  pct_better  calib  slope  control_slope`
(one line per site class; snps and calibration_rows are row counts after the neighbour filter;
pct_better 2 decimals, calib 5 significant digits, slopes 4 decimals).
Also write `OUT_PREFIX.snps.tsv`: one line per SNP row (both classes) with
`site_class  position  major  minor  count_major  count_minor  y  x  xc` (letters as ACGT, position
0-based in the joined reference coordinate, x and xc with 6 significant digits).

---------------------------------------------------------------------------------------------
## What to run when the script is written

Outputs go to `data/recount/` (create it).
1. Self-checks of your own on tiny hand-made inputs (keep them inside the script behind a
   `selftest` command): at least pair counting on a short string, the Hann taper/amplitude on a
   pure cosine, the lining-up rule on a small synthetic genome with a few planted SNPs, a deletion
   and a reverse-complemented contig, and the syn() table on a hand-written gene.
2. `scan` on `data/_listing/recount_scan_sample.tsv`
   -> `data/recount/scan.tsv`.
3. `species` for "Prevotella phocaeensis" and for "Prevotella disiens" with
   `data/_listing/species_sets.tsv`
   -> `data/recount/Prevotella_phocaeensis.*` and `data/recount/Prevotella_disiens.*`.
Long commands (over ~2 minutes) should be run in the background and waited for.

Final report (short): the commands run, where the outputs are, run times, every ambiguity you
resolved and how, and anything in the spec that you believe is wrong or impossible. Do not
describe results as right or wrong; you have nothing to compare them with.

---------------------------------------------------------------------------------------------
# Part C (added later): the adjusted fit, the frequency weight and the pooling

Part C extends the same script with two more commands. The hard rules above still hold, with one
exception: the `pool` command reads `results/species_slopes.tsv` as its input data.

## C1. `extra`: adjusted and frequency-weighted slopes for one species

`recount_independent.py extra SPECIES_SETS.tsv DATA_DIR "Species name" OUT_PREFIX`

Everything of Part B up to and including B7 is unchanged (the script may reuse its own saved
`OUT_PREFIX.calls.npy` if present). Each row of B7 gets three more attributes:

- n5 and n3, the reference letters next to the position, in the row's orientation. With s = +1
  (intergenic rows, and silent rows of a gene on strand +1): n5 = reference letter at position - 1,
  n3 = reference letter at position + 1. With s = -1: n5 = complement of the reference letter at
  position + 1, n3 = complement of the reference letter at position - 1.
- gc3 (silent class only): for the gene that holds the position, read the whole gene in its own
  orientation as codons (all of them, first and last included); among the third letters that are
  valid, the share that is G or C.
- w (SNP rows only) = (count_major - count_minor) / (count_major + count_minor).

Adjusted model, logistic regression by maximum likelihood, no penalty:
  logit P(y = 1) = I[type] + A[type, n5] + B[type, n3] + D[type] * (gc3 - mean gc3 of the rows in this fit) + coef * z
that is: a separate intercept for each of the 6 types; within each type an additive effect of the
letter n5 (4 levels) and an additive effect of the letter n3 (4 levels); within each type a slope
on gc3 (silent class only; the intergenic class has no gc3 term); and one common coefficient on z.
Only `coef` matters; any full-rank way of coding the other terms gives the same `coef`. Types or
levels that do not occur in the rows are simply absent.

Fits, per site class (z says what the common coefficient multiplies):
- c_plain = B8's c (model of B8, calibration rows, z = x).
- c_adj   = adjusted model, calibration rows, z = x.
- slope_adj        = (adjusted model, SNP rows, z = x)      / c_adj
- control_adj      = (adjusted model, SNP rows, z = xc)     / c_adj
- slope_w_plain    = (model of B8,   SNP rows, z = w * x)   / c_plain
- slope_w_adj      = (adjusted model, SNP rows, z = w * x)  / c_adj
- control_w_adj    = (adjusted model, SNP rows, z = w * xc) / c_adj
- ceiling = mean of w over the SNP rows.

Output `OUT_PREFIX.extra.tsv`, tab-separated with header
`species  site_class  snps  calib_adj  slope_adj  control_adj  slope_w_plain  slope_w_adj  control_w_adj  ceiling`
(calib_adj 5 significant digits, the rest 4 decimals; one line per site class).

## C2. `pool`: random-effects pooling

`recount_independent.py pool SPECIES_SLOPES.tsv OUT.tsv`

SPECIES_SLOPES.tsv is tab-separated with a header; use the columns `species, role, variant,
site_class, snp_subset, model, scale, component, slope, se`. Keep the rows with role = periodic,
variant = main, site_class = silent, snp_subset = all, model = adjusted. For each of the 8
combinations of scale in (major_allele, frequency_weighted) and component in (whole,
control_whole, one_turn, control_one_turn), pool the species' slopes (there should be 17):

  w_i = 1 / se_i^2;  fixed = sum(w_i * slope_i) / sum(w_i);  Q = sum(w_i * (slope_i - fixed)^2)
  tau2 = max(0, (Q - (k - 1)) / (sum(w_i) - sum(w_i^2) / sum(w_i))),  k = number of species
  v_i = 1 / (se_i^2 + tau2);  pooled = sum(v_i * slope_i) / sum(v_i);  se_pooled = 1 / sqrt(sum(v_i))
  lo = pooled - 1.96 * se_pooled;  hi = pooled + 1.96 * se_pooled

Output OUT.tsv with header `scale  component  species  pooled  lo  hi` (4 decimals).

## What to run for Part C

1. Extend `selftest` with a check of the adjusted fit on made-up rows where the true coefficient
   is known, and a check of the pooling on a hand-computed example.
2. `extra` for "Prevotella phocaeensis" and "Prevotella disiens" -> `data/recount/<Species>.extra.tsv`
3. `pool results/species_slopes.tsv data/recount/pool.tsv`

---------------------------------------------------------------------------------------------

# Part D (added later): the outgroup tests of page section 3

Command:
`python -I recount_independent.py outgroup SPECIES_SETS.tsv DATA_DIR "Species name" OUT_PREFIX OUTGROUP_1 OUTGROUP_2`

OUTGROUP_1 and OUTGROUP_2 are assembly accessions of two genomes of other species; their
sequence files are found in DATA_DIR exactly like the species' own genomes. The command needs
CALLS of the species (Part B); it may reuse `OUT_PREFIX.calls.npy` after checking it against the
reference, or rebuild it. Everything in B1-B6 applies unchanged (the pattern and the scores are
computed from CALLS only; the outgroups play no part in them). p2 is Part A's p2 of the reference,
as in B5.

## D1. Outgroup letters
Line up each outgroup genome against the species' reference exactly as in B2. This gives, for
every reference position, a letter OUT1 and a letter OUT2 (or "uncalled").

## D2. Sites
- fourfold position: a coding position (B4) at which syn(b, position) is true for all four b.
- The codon of a coding position: the kept codon it lies in (three consecutive positions).
- An outgroup letter at a fourfold position p is VALID if the outgroup is called at p AND at the
  two other positions of p's codon the outgroup is called and carries the reference's letter.
  Otherwise treat the outgroup as uncalled at p.
- SNP (this part only): usable AND nall == 2 AND (count of the rarer letter) >= 2. (A tie between
  the two counts is allowed here.)
- fourfold SNP: a SNP at a fourfold position. snps_in_class = their number.
- polarised SNP: a fourfold SNP at which OUT1 and OUT2 are both valid, are the same letter, and
  that letter is one of the SNP's two letters. That letter is the ancestral letter A, the other
  the derived letter D. k = number of rows of CALLS with D; n = (rows with A) + (rows with D).
- fixed difference: a monomorphic fourfold site (B3) at which OUT1 and OUT2 are both valid, are
  the same letter o, and o differs from the reference letter r.
- sites_compared = number of monomorphic fourfold sites at which OUT1 and OUT2 are both valid.
  branch_first = those of them with OUT1 != r and OUT2 == r; branch_second = those with
  OUT2 != r and OUT1 == r.

## D3. Change in fit
Calibration c for the class "fourfold": calibration rows as in B7 for every monomorphic fourfold
site and every letter b different from the reference letter (first = r, second = b; gene
orientation; rows with an invalid neighbour dropped), fitted as in B8 ("c").
- polarised SNP at p:  d = c * (score(D, p) - score(A, p));  dc = c * (control(D, p) - control(A, p)).
- fixed difference at p:  f = c * (score(r, p) - score(o, p));  fc = c * (control(r, p) - control(o, p)).
(D, A, r, o are genome-strand letters, as score() expects.)

Everything below is computed twice: component "whole" uses d and f, component "control" uses dc
and fc in their place.

## D4. Test A: frequency difference
For a polarised SNP and j = 1..9:
  H(j) = C(k, j) * C(n - k, 10 - j) / C(n, 10)   (0 when j > k or 10 - j > n - k; C = binomial coefficient)
Use the polarised SNPs with n >= 10 and d != 0. Let m = the median of |d| over them (for an even
count the mean of the two middle values). Keep the SNPs with |d| >= m.
  improving = kept SNPs with d > 0, worsening = kept SNPs with d < 0.
  mean of a group = (sum over its SNPs and over j of H(j) * j / 10) / (sum over its SNPs and over j of H(j)).
  freq_diff = mean(improving) - mean(worsening).
Report n_improving, n_worsening (numbers of SNPs), mean_improving, mean_worsening, freq_diff.

## D5. Test C: McDonald-Kreitman ratio
  fixed_improving = fixed differences with f > 0;  fixed_worsening = with f < 0.
  snp_improving = polarised SNPs (any n) with d > 0;  snp_worsening = with d < 0.
  ln_mk = ln( (fixed_improving / fixed_worsening) / (snp_improving / snp_worsening) ).

## D6. Test B: selection slope
SNPs used: polarised, n >= 10, d != 0. Call their number N.

Error share. Count table M[x][y] over the monomorphic fourfold sites at which OUT1 and OUT2 are
both valid and are the same letter o: x = the reference letter, y = o, both converted to gene
orientation. e[x][y] = M[x][y] / (sum over y of M[x][y]). For a SNP with ancestral A and derived D,
converted to gene orientation a and dd:  eps = e[dd][a] / (e[dd][a] + e[a][a]).
error_share = the mean of eps over the N SNPs.

Weight rho. Edges = the 10%, 20%, ..., 90% quantiles of |d| over the N SNPs (linear interpolation
between order statistics, numpy.quantile's default). A SNP's bin = the number of edges that are
<= its |d| (0..9). For each bin: P = 1 + number of its SNPs with d > 0, Q = 1 + number with d < 0.
rho = Q / P for a SNP with d > 0, and P / Q for a SNP with d < 0.

Model. For a real number g and j = 1..9:
  B(j, g) = 10 / (j * (10 - j)) * (1 - exp(-g) * M(j, 10, g)) / (1 - exp(-g)),   B(j, 0) = 1 / j,
  where M(a, b, z) is Kummer's confluent hypergeometric function 1F1 (scipy.special.hyp1f1).
  (For g < 0, exp(-g) * M(j, 10, g) equals M(10 - j, 10, -g), which is numerically safer.)
  tilt(j, g) = j * B(j, g).
  With positive numbers r_1 = 1, r_2, ..., r_9:  q(j, g) = r_j * tilt(j, g) / (sum over j' of r_j' * tilt(j', g)).
Log-likelihood of SNP i for a slope s:
  L_i = sum over j = 1..9 of H_i(j) * ln( ((1 - eps_i) * q(j, s * d_i) + eps_i * rho_i * q(10 - j, -s * d_i))
                                          / ((1 - eps_i) + eps_i * rho_i) )
Maximise the sum of L_i over s and r_2..r_9. Report s as `slope`.
Repeat with eps_i = 0 for every SNP; report that s as `slope_no_error`.
(The slopes will be compared with another program to 2 decimals; make sure the optimiser has
converged, for example by restarting it from its own answer.)

## D7. Output
`OUT_PREFIX.outgroup.tsv`, tab-separated with header `species  component  quantity  value`.
One line per quantity. With component "all" (written once): genomes, p2, calib, snps_in_class,
snps_polarised, fixed_differences, sites_compared, branch_first, branch_second, error_share.
With component "whole" and again with component "control": n_improving, n_worsening,
mean_improving, mean_worsening, freq_diff, fixed_improving, fixed_worsening, snp_improving,
snp_worsening, ln_mk, slope, slope_no_error.
Counts as integers, everything else with 5 significant digits.

## What to run for Part D
Extend `selftest` with hand-made checks of the new pieces (H, the median rule, the Kummer
identity, the codon rule on both strands, a tiny likelihood whose maximum you can verify by a
grid search). Then run `species` (if its outputs are missing) and `outgroup` for the two species
named in your instructions.
