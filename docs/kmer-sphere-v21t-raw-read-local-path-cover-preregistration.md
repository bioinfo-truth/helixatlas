# V21t raw-read ordered local path-cover engineering replay

## Status and scope

This is a revealed-development engineering replay for GitHub Issue #120, not
an independent qualification. V21r observability outcomes and the targeted
substitution debugging result were already visible before this contract was
frozen. The replay therefore tests implementation invariants and exposes all
scheduled cells; it cannot support a new sensitivity claim.

V21t replaces the invalid requirement that one read must contain both sides of
a local factor. Every exact coordinate interpretation licensed by a major-path
k-mer anchor remains a read-placement alternative. Each non-major interval is
emitted as a coordinate-lifted partial pathlet. Pathlets may form a concrete
local `A -> ... -> C` cover only when their lifted nodes agree on an overlap or
their adjacent k-mers form one exact sphere shift. No read-count, coordinate
vote, truth sequence, strain catalog or biological admission threshold is used.

The adapter stops at local path-equivalence hypotheses. Paired-link plugins and
the production caller are outside this replay.

## Frozen replay

- Source: the six-genome V21r panel.
- Technical seed: `2026082103`.
- Geometry: `gapped_narrow`.
- Positive schedule: all 18 loci (six substitution, six donor segment and six
  tandem repeat).
- Matched no-target schedule: the same 18 cells after retaining only latent
  `major:*` fragments.
- Local Top-K: eight hypotheses per deterministic resolution block.
- Truth is opened only after candidate-free graph extraction for membership
  evaluation.

V21r reports complete truth-edge observation for ten positive cells: all six
substitutions, one donor segment and three tandem repeats. The remaining eight
cells are published but are not reclassified as algorithmic false negatives
when the raw read union lacks at least one truth edge.

## Gates

1. Retain the truth event in local Top-K for all six substitution cells.
2. Retain the truth event for all ten fully truth-edge-observable cells.
3. Retain the alternate truth event in zero of 18 matched-major-only cells.
4. Use at most 64 quotient path-cover states per cell.
5. Keep the K=8 separator-message upper bound at or below 512 entries per cell.
6. Complete each cell within 0.25 seconds and the replay below 2 GiB peak RSS.
7. Confirm truth-free construction, no biological hard threshold, no global
   path Cartesian product and no production-caller change.

The no-target gate concerns the frozen alternate truth, not the existence of
all soft alternatives. Repeat-derived or sequencing-error alternatives remain
represented when licensed by the observations.

## Stop rule

Publish all 36 rows. Stop for discussion if a completely observable truth is
deleted, a matched no-target retains the frozen alternate truth, an output
depends on input order, or a resource gate fails. Do not tune a threshold,
select a seed, hide incomplete-edge cells or reinterpret this replay as
qualification.
