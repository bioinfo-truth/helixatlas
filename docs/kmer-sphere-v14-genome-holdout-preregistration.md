# K-mer sphere V14 multi-genome holdout preregistration

## Question and scope

V14 asks whether local neighborhood-branch evidence learned from complete NCBI
genomes transfers to previously unseen genomes after those genomes are converted
to whole-genome paired short-read mixtures.  The output labels remain
`HDE04-neighborhood` and `HDE06-neighborhood`; V14 does not claim terminal
HDE04/HDE06 strain identification.

This experiment replaces the blocked search for empirical HDE06 read sets with
a controlled biological holdout benchmark.  The independent unit is a held-out
genome.  Random seeds are technical replicates nested within that genome.

## Leakage boundary

Each evaluation fold removes its test genome before any fold-specific marker is
accepted.  The genome contributes neither neighborhood prevalence/support nor
outside-panel absence evidence.  It is used only after the signature is frozen
to generate a read-equivalent library outcome.  The two anchor-source genomes,
HDE04 and HDE06, cannot satisfy this rule because candidate anchors originate
from them.  They are therefore reported only as internal process controls and
are excluded from sensitivity and minimum-detection-depth estimates.

All four non-reference HDE06-neighborhood genomes are positive holdouts.  Eight
HDE04-neighborhood genomes are selected without outcome data by first choosing
one stable-hash representative per non-HZI submitter and then taking the first
eight stable-hash-ranked submitter representatives.  Eight strict-negative
genomes outside both neighborhoods are selected by increasing minimum V7 sketch
distance to either target.  The common background and opposite-neighborhood
reference are known nuisance components, not independent test genomes.

## Fold-specific signatures and caller

Candidate 31-mers come only from V7's surviving 150 bp anchors.  Within a fold,
a marker must be single-copy in the anchor-source reference, single-copy in at
least 80% of the remaining core-quality neighborhood members, supported by at
least three remaining submitter cohorts, and absent from every observed genome
outside the neighborhood except the held-out test genome.  An anchor retains
markers from at least two islands, with at least three markers per island and a
minimum 60 bp marker span.

The aggregation rule is the locked V8b candidate `sparse_o8_t8_c050`: at least
eight occupied anchors, at least eight phased paired fragments in total, and no
more than 50% of the evidence at one anchor.  It may not be retuned in V14.

## Read-generating model and factors

The generator models uniform PE150 fragments with a fixed 350 bp insert and
0.2% independent substitution error.  It uses exact Poisson thinning of the
complete whole-genome fragment process: all fragments contribute to library
coverage, while only fragments capable of retaining exact markers from two
islands are instantiated as caller evidence.  This is distributionally exact
for the frozen phased-marker caller but is not a materialized FASTQ benchmark.
V9 already tested the FASTQ parser/oracle equivalence; V14 tests biological
genome holdout, not parser behavior.

Positive holdouts cross target coverages `0`, `0.05`, `0.1`, `0.25`, `0.5`,
`1`, and `2` genome equivalents in two contexts:

1. `outside_background`: total coverage is held at 10x with a known genome
   outside both neighborhoods;
2. `opposite_neighborhood_10x`: the target is challenged by 10x of the opposite
   neighborhood's anchor-source reference.

Each cell has three deterministic seeds.  Strict-negative holdouts are tested
alone at 10x with three seeds.  HDE04 and HDE06 process controls use 0.25x,
0.5x, and 1x against outside background with two seeds.  Library order is
stable-hash randomized before outcomes are generated.

## Endpoints and frozen gates

Primary sensitivity is genome-level: a held-out genome is detected in a cell
when at least two of three nested seeds call its true neighborhood.  Seed-level
sensitivity is secondary.  False-positive rate is evaluated per absent label
and per strict-negative genome.

The frozen gates are:

1. zero leakage-audit violations;
2. every fold retains at least eight callable anchors for each label;
3. at least 75% genome-level sensitivity for each label at 1x in outside
   background;
4. at least 75% genome-level sensitivity for each label at 2x against the 10x
   opposite-neighborhood challenge;
5. no calls of either label in any strict-negative library; and
6. complete execution below 16 GB peak RSS.

Minimum reliable detection depth is descriptive: the lowest non-zero depth in
each label/context at which at least 75% of held-out genomes are detected.  It
is reported as `not reached` if no tested depth qualifies.

## Band diagnostics

For each label and library V14 records occupied anchor count, total phased
fragments, maximum single-anchor concentration, inverse-Simpson effective
anchor count, occupied-anchor support CV, median occupied-anchor support,
occupied-anchor fraction, and effective-band fraction.  Here "band width"
means the effective number/fraction of independent local branch anchors carrying
evidence, not physical read-cloud width and not abundance.  V14 does not infer
conserved-flank density before and after a branch; that requires a separately
frozen flank-aware mapper.

## Required outputs

- frozen contract, fold definitions, signatures, and randomized library table;
- fold-specific leakage audit and signature counts;
- per-library calls and band diagnostics;
- genome- and seed-level sensitivity, strict-negative false-positive rates,
  minimum reliable detection depth, frozen-gate decisions, and resource use;
- summary figures, tests, and a findings report that separates internal process
  controls from biological holdout performance.
