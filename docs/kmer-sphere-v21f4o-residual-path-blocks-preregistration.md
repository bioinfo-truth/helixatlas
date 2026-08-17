# V21f4o preregistration: multi-pair residual path blocks

Issue: https://github.com/bioinfo-truth/helixatlas/issues/54

## Question and boundary

Can fragment-level path blocks recover V21f4n presence failures when every truth
edge is observed but per-edge replication is sparse, without converting isolated
read errors into H1 calls?

This is a targeted remediation study, not a new accuracy estimate. The ten known
V21f4n development cells that were fully truth-edge observable but did not report
H1 define the development rescue set. Previously observed internal-validation
outcomes are diagnostic only and are not retuned or relabeled as blind. V21b
reserved-heldout remains sealed.

The independent biological unit remains source-genome by locus. Conditions and
seeds nested within a locus are technical observations. Cell counts are reported
to diagnose mechanism; they are not treated as independent genomes.

## Frozen mechanism pilot

Four rescue cells are selected before V21f4o caller outcomes:

1. `GCF_019249765.2_v21f4n_2`, copies 5, perfect, 2x, insert 420,
   constant quality, seed 2026081806;
2. `GCF_019249765.2_v21f4n_1`, copies 3, perfect, 0.5x, insert 220,
   constant quality, seed 2026081805;
3. `GCF_009493705.1_v21f4n_1`, copies 5, interrupted, 0.5x, insert 420,
   constant quality, seed 2026081805;
4. `GCF_009493705.1_v21f4n_1`, copies 8, perfect, 2x, insert 220,
   cycle quality, seed 2026081806.

The set spans both development genomes, three loci, low/high depth,
overlapping/gapped geometry, perfect/interrupted topology, and the one development
cell whose old corridor returned no distinct frontier. Each positive is paired
with the frozen no-target cell having the same genome, locus, insert, quality, and
seed. Pilot success requires H1 in at least 3/4 positives and 0/4 no-targets.

## Frozen inference

- Keep the V21f4n depth-leading major path and the at-most-64-path, width-128
  candidate-free observed sphere frontier. No reference strain sequence enters
  inference.
- Compare each complete frontier path with the major path as maximal specific
  path blocks. Adjacent k-mers from one read never become independent votes.
- Score the original base observations against H0 major/error and H1
  major-plus-one-path using their Phred probabilities. Fit alternate fraction only
  over the fixed grid `{0.05,0.10,0.20,0.30,0.40}`.
- One fragment can support H1 only when it contains at least three distinct
  candidate-specific base events and fragment log evidence is at least 4.0.
  A one- or two-event path requires at least two distinct physical fragments.
- Pay `log(1 + 3 * path_edges)` for every disconnected candidate-specific block.
  Require nonnegative net gain and support for every block.
- Count each physical fragment once. Byte-identical R1/R2/quality families define
  a conservative molecule lower bound; uncollapsed records define an upper bound.
  H1 is reported only from the lower bound. Upper-only support returns
  `molecule_identity_ambiguous`.
- Pair orientation and insert likelihood are retained as an evidence channel, but
  missing mate placement cannot erase strong sequence evidence from the mapped
  mate in a gapped library.

## Development expansion

The implementation is frozen after the four-cell pilot. It is then applied once
to all ten V21f4n development rescue cells, the 29 prior completely observable
development H1 cells, and all 32 development no-target cells.

Expansion gates are:

- rescue H1 in at least 8/10 fixed failures;
- retain H1 in all 29 prior completely observable development H1 cells;
- no-target H1 no more than 1/32, with zero preferred;
- isolated one-fragment/one-event errors rejected in deterministic controls;
- two distinct fragments supporting one event retained;
- one fragment supporting at least three coherent events retained;
- exact-duplicate upper-only support reported ambiguous, never unique H1;
- deterministic results, zero reference candidates, and peak RSS below 2 GiB.

Truth sequence and observability are evaluation-only. The caller receives reads,
qualities, entrance/exit, the inferred major path, and observed sphere frontier.

## Stopping rule

Pilot failure freezes the mechanism result and stops expansion. Expansion failure
freezes the development boundary and does not authorize fresh validation. A full
development pass authorizes only a separately preregistered experiment on newly
generated loci; it does not open V21b reserved-heldout genomes or authorize V21g.
