# K-mer sphere v8b sparse cross-anchor aggregation preregistration

Status: frozen on 2026-08-02 after inspecting the completed v8 result and
before generating any v8b fresh-seed held-out library outcome.

## Question and scope

V8 showed that failed 0.5x libraries usually contained exact multi-island
phased fragments at many distinct identity anchors, but rarely contained two
fragments at three of the same anchors. V8b asks:

> Can sparse phased evidence be pooled across independent neighborhood
> identity anchors without introducing calls in absent-label or concentrated
> mechanism controls?

V8b changes only the library-level aggregation rule. The v7/v8 neighborhood
definitions, 249 identity anchors, 10,553 signature marker occurrences,
representative genomes, hard negatives, paired-fragment model, coverage and
error conditions are immutable. Calls mean `HDE04-neighborhood` or
`HDE06-neighborhood` presence, never terminal strain identity.

## Sequential design and independent units

The completed 102 v8 libraries are the development set because their results
motivated this experiment. They cannot be treated as confirmatory evidence.
Candidate aggregators and the deterministic selection order below are frozen
before development replay.

After one rule is selected and written to a checksum-locked selection
artifact, a 102-library held-out schedule repeats the same biological designs
with independent seeds. Six additional held-out controls place 20 exact
phased fragments at each of only two anchors (three controls per label). The
108 held-out libraries are generated only after selection is locked.

The independent evaluation unit is a complete library. Anchors and fragments
are nested observations, not biological replicates. Fresh simulation seeds
test technical repeatability; the held-out set does not add independent
genomes or temporal catalog confirmation.

## Frozen evidence and diagnostics

A fragment supports an anchor only if its paired reads retain exact signature
31-mers from at least two distinct marker islands. This within-fragment phase
rule is unchanged from v8. For each label and library v8b records:

- number of anchors with at least one phased fragment (`occupancy`);
- total phased fragment count across those anchors (`mass`);
- maximum single-anchor fraction of total mass (`concentration`);
- effective anchor count, `(sum counts)^2 / sum(counts^2)`; and
- coefficient of variation across occupied anchors (`bandwidth CV`).

Bandwidth measures describe evidence distribution; they are not abundance
estimates and do not change identity scope.

## Frozen candidate rules

The v8 baseline calls a label when at least three anchors each contain at
least two phased fragments. It is replayed as a reference candidate.

Sparse candidates form the complete 3 x 3 x 3 grid:

- minimum occupied anchors: 3, 5, or 8;
- minimum total phased fragments: 3, 5, or 8; and
- maximum single-anchor fraction: 0.50, 0.70, or 1.00.

A sparse candidate calls only when all three requirements pass. No truth,
source accession, abundance or genomic coordinate enters the rule.

## Frozen development selection

Each candidate is evaluated on the original v8 library draws. It is feasible
only if it passes every original v8 biological and specificity gate:

1. standard 3x sensitivity at least 90% for each label;
2. low-abundance 0.5x sensitivity at least 70% for each label;
3. high-error 3x sensitivity at least 80% for each label;
4. every represented submitter cohort yields a standard call;
5. zero calls for a label in every library where that label is absent;
6. both labels in at least five of six dual-positive libraries; and
7. zero calls in all one-anchor phased and three-anchor unphased controls.

Among feasible candidates, selection is lexicographic: maximize the lower of
the two low-abundance sensitivities, then their sum, then complete dual calls;
remaining ties prefer more occupied anchors, more total fragments and a lower
single-anchor concentration limit, in that order. Candidate IDs provide the
final deterministic tie-break. If none is feasible, v8b stops without opening
held-out outcomes.

## Frozen held-out gates

The selected rule is applied once to the 108 fresh-seed libraries. The seven
development gates are repeated unchanged. Additionally:

- all six two-anchor high-concentration controls must abstain;
- all 108 libraries must complete; and
- peak RSS must remain below 16 GB.

The v8 baseline is evaluated on the same held-out evidence for descriptive
comparison but cannot replace or modify the locked selected rule. V8b
authorizes a materialized FASTQ/full-caller experiment only if every selected-
rule held-out gate passes.

## Required artifacts

- checksum-locked candidate and development/held-out schedules;
- development evidence, all candidate calls and gate summaries;
- a separate locked selection artifact;
- fresh-seed held-out evidence, selected and baseline calls and gates;
- tests for exact v8 replay, seed separation, selection determinism,
  concentrated-control abstention and artifact locks;
- a summary figure and findings report that distinguish technical held-out
  replication from biological or temporal validation.
