# V21m real-E0 bubble extraction audit preregistration

Issue: [#112](https://github.com/bioinfo-truth/helixatlas/issues/112)

## Question and unit

Can the frozen V21k pair-independent E0 be compiled into one event per observed
bubble, with exact read/quality provenance and separately published local and
paired relations, before V21l evaluates error versus minor-path explanations?

The experimental unit is one frozen local E0 component. This is an
outcome-informed extraction audit on revealed data, not a new qualification.
Cells are blocked by role: two known V21k false-H1 mechanisms and one real
multi-event positive component. Each perturbation is paired within the same
cell so genome, locus, coverage, qualities, and read content remain fixed.

## Frozen compiler

- Event proposal sees the oriented read multiset but not mate linkage.
- Exact duplicate reads collapse by sequence and quality content hash.
- A maximal directed linear specific-edge factor is one event; its k-mer edges
  are never counted as independent observations.
- Unique major-sphere k-mers vote for each read's relative coordinate. At least
  two anchors, an 80% unique offset majority, and unanimous event-coordinate
  votes are required.
- Alternate and major support count unique projected reads. Per-read Phred is
  retained; it is never pooled across unrelated reads.
- A local relation requires two events on the same observed read. Paired
  relations are computed later from opposite mates and cannot create events.
- Only one-base events enter the current V21l same-substitution likelihood.
  Compound events remain explicit and unresolved rather than being scored by an
  invalid single-base model.
- Ambiguous, nonlinear, incompletely anchored, or resource-exceeding factors
  abstain explicitly.

## Frozen cells and expected semantics

1. *K. pneumoniae* V21k false H1: collapse 21 edges to one coordinate-349
   single-base event, two Q27 alternate reads (`major:9/R2`, `major:15/R2`),
   seven major reads, no relation, V21l unresolved, no presence.
2. *S. enterica* V21k false H1: collapse 21 edges to one coordinate-380
   single-base event, two Q27 alternate reads, six major reads, no relation,
   V21l unresolved, no presence.
3. *S. aureus* GCF_000013425.1 substitution positive: recover three true-path
   factors at coordinates 265, 292, and 314 with edge counts 24, 16, and 1;
   divergent-base counts 24, 23, and 1; support counts 2, 2, and 3; and two
   same-read relations connecting the full three-event component. The two
   compound events remain outside V21l and the single-base event remains
   unresolved without manufacturing H1.

## Paired controls and gates

- reverse read input order and rename every pair label: semantic hash unchanged;
- duplicate an input pair while reusing the same frozen E0: exact-read collapse
  leaves event/relation semantics unchanged;
- replace event-to-read associations with disjoint identifiers while preserving
  every event marginal: the two local relations disappear;
- every extracted positive factor must be a truth-path edge subset for evaluation
  only; truth is forbidden from extraction;
- zero unexpected factor abstentions, paired relations, path materialization,
  reference candidates, and rank pruning;
- at most 3 events, 2 relations, 64 stored observation states, 10 seconds per
  cell, and 1 GiB process peak RSS.

## Stopping and continuation rule

Run once and publish without repairing fixtures, thresholds, or source code. Any
failed semantic, provenance, safety, or resource gate is an anomaly and stops the
automatic issue chain for discussion. If all gates pass, close #112 and
automatically open the next issue for full development replay integration. That
replay remains development-only and cannot reinterpret V21k.
