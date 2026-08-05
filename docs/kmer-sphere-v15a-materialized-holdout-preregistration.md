# K-mer sphere V15a materialized genome-holdout preregistration

## Question and claim boundary

V15a asks whether V14's leakage-free genome-holdout conclusions survive a real
gzip FASTQ path.  It materializes complete uniform PE150 libraries, parses them
back from disk and applies the unchanged fold-specific signatures and locked
`sparse_o8_t8_c050` caller.  It does not tune a caller, define new labels, or
estimate open-world performance.

The output labels remain the V7 HDE04 and HDE06 neighborhoods.  Exact HDE04 or
HDE06 isolate presence is not identifiable from these signatures.

## Experimental units and selection

The held-out genome is the biological unit.  Two FASTQ seeds per condition are
technical replicates nested within that genome.  Reads, pairs, markers and
anchors are measurements, not independent replicates.

V15a contains all four non-reference HDE06 holdouts from V14.  Four HDE04
holdouts are fixed before V15a FASTQ generation to span V14 behavior and genomic
distance: F3-48 is the hardest clean 0.25x case, Indica is a typical case,
Ncuspy 516 is a close genomic neighbor and Prevotella copri BgG5_1 supplies a
distinct submitter/distance stratum.  This outcome-stratified selection makes
V15a an implementation/transport audit, not a fresh biological validation.

The four closest V14 strict-negative genomes are included.  Each positive or
negative test accession remains excluded from its frozen V14 fold signature;
V15a neither rebuilds nor edits those signatures.

## Factor layout

Each positive genome crosses target depth `0`, `0.1`, `0.25` and `0.5`x with:

1. `outside_background`, in which a known outside-both genome fills the total
   library to 10x; and
2. `opposite_neighborhood_10x`, in which the target is mixed with 10x of the
   opposite neighborhood's anchor-source reference.

Every cell has two new deterministic FASTQ seeds.  Each strict-negative genome
is materialized alone at 10x with two seeds.  This yields 128 positive-fold and
8 strict-negative libraries, randomized by stable hash before results open.

Fragments are uniform within valid contig starts, with a fixed 350 bp insert,
150 bp mates and 0.2% independent substitutions.  Pair counts are computed from
coverage and observed genome length before generation.  FASTQ qualities are
fixed at `I`; indels, empirical quality decay, GC/library bias and insert-size
dispersion are outside V15a.

## Frozen V14 comparison

For every positive genome/context/depth cell, the contract records its three
V14 Poisson-thinned target-label calls:

- `robust_call` when V14 called 3/3 seeds;
- `robust_abstain` when V14 called 0/3 seeds; and
- `boundary` otherwise.

The new FASTQ results cannot change these classes.  Robust-class concordance is
evaluated per V15a library; boundary cells are reported but excluded from that
gate.  Selected-subset V14 and V15a seed sensitivities and effective-band
fractions are compared descriptively.  They are independent stochastic draws,
so exact Poisson/FASTQ counts are neither expected nor required.

## Manifest and FASTQ equivalence

During materialization, every mutated read pair is scanned in memory and written
to a coordinate/checksum manifest.  The gzip FASTQs are then reopened, paired by
read ID and rescanned in batches.  Frozen equivalence requires exact agreement
for pair totals, every library-by-anchor count, band metrics and calls.  This
tests serialization, gzip parsing, pair synchronization and scanner transport;
V11 already supplied the independent DNA-string oracle for the numeric scanner.

## Frozen gates

V15a passes only if all gates pass:

1. all non-reference test accessions remain excluded from their fold signatures;
2. all 136 libraries complete and every manifest/FASTQ pair total matches;
3. all manifest-oracle and parsed-FASTQ anchor counts, metrics and calls agree
   exactly;
4. at least 90% of V15a target-label outcomes in V14 `robust_call` or
   `robust_abstain` cells match their frozen class;
5. at least 75% of held-out genomes for each label are detected in both seeds at
   0.5x, separately in each context;
6. no true target label is called at target depth zero;
7. the 10x opposite-neighborhood reference is called in every relevant library;
8. neither label is called in any strict-negative library;
9. all FASTQ/manifest checksums are recorded and peak RSS remains below 16 GB.

The 0.1x and 0.25x sensitivity cells, V14/V15a differences and band width are
secondary/descriptive.  Failure is attributed to generation, serialization,
scanner transport, stochastic boundary behavior or biological/caller behavior
without post-outcome threshold changes.

## Required artifacts

- frozen contract with source hashes, fold IDs, randomized library schedule and
  immutable V14 reference classes;
- ignored gzip FASTQ and manifest files with tracked hashes and byte counts;
- per-library pair reconciliation, exact anchor counts, calls and band metrics;
- selected-subset V14/V15a sensitivity and band comparisons;
- frozen gates, resource audit, summary figure, tests and findings report.
