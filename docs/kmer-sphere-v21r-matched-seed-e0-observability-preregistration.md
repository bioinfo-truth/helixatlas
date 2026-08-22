# V21r preregistration: matched-seed E0 observability audit

Issue: [#118](https://github.com/bioinfo-truth/helixatlas/issues/118)

## Question and boundary

V21q observed E0 truth membership in only 9/18 narrow cells versus 16/18 wide
cells.  That qualification used one technical seed and geometry-specific random
streams, so its absolute recovery result cannot distinguish an insert-geometry
effect from ordinary short-read placement variance.

V21r is a revealed-development sampling audit, not a caller experiment or a new
qualification.  It reuses the consumed V21q genomes and loci only to ask whether
the pair-independent E0 carrier receives enough evidence under repeated,
prospectively frozen sampling.  It does not run paired refinement, bubble
extraction, denoise, cover merge, ranking, or H1 emission.  V21q remains a failed
qualification regardless of this outcome.

## Experimental structure

- The independent biological unit is the source genome.
- Locus/context, geometry, and technical seed are repeated measurements nested
  within genome.  Technical seeds estimate sampling variance and never add genome
  degrees of freedom.
- The six consumed V21q genomes and their 18 frozen loci are reused unchanged.
- Every locus is evaluated under `gapped_narrow` and `gapped_wide` at the unchanged
  V21q dominant/alternate depths, error rate, read length, and insert contracts.
- Twenty-four seed labels are frozen.  The V21q label `2026082001` is included for
  orientation, but V21r deliberately uses a new common-random-number generator and
  is not an exact V21q replay.
- For a genome/locus/seed block, the random stream excludes geometry.  Narrow and
  wide therefore share fragment-count, normal, start-quantile, error, and shuffle
  draws while the frozen insert distribution transforms those draws differently.
- Run order is deterministically randomized after the full blocked schedule is
  constructed.

The design contains 6 genomes x 3 contexts x 24 seeds x 2 geometries = 864
two-strain cells.  No no-target cells are needed because V21r neither emits nor
tests presence calls.

## Frozen measurements

For every cell V21r records:

- pair count and raw truth-edge observable fraction at the E0 k-mer size;
- pair-independent E0 truth membership;
- start/accept boundary availability;
- replicated specific edges, local factors, compatible factors, lifted walks,
  state count, resource status, and elapsed time;
- one exclusive attribution for E0 absence: missing start, missing exit, no
  replicated factor, no compatible factor, incomplete raw truth-edge observation,
  or residual resolution-language mismatch.

Rates are reported pooled, by genome, by context, by locus, and by technical seed.
The primary geometry contrast is the narrow-minus-wide difference averaged within
each genome.  Its one-sided exact sign-flip p-value uses six genome differences,
not 432 seed/locus measurements as independent replicates.

## Decision rules

V21r has integrity and resource gates, not a caller-sensitivity qualification
gate.  It requires the exact schedule, exact source/code hashes, matched pair
counts within every locus/seed block, zero E0 resource-unresolved cells, at most
200,000 stored states, at most 10 seconds per cell, and at most 2 GiB peak RSS.

A systematic narrow-geometry deficit is declared only when both conditions hold:

1. genome-macro narrow-minus-wide E0 membership is at most -10 percentage points;
2. the one-sided exact genome sign-flip p-value is at most 0.05.

The empirical per-seed distributions and the V21q 9/18 and 16/18 reference points
remain descriptive.  No seed may be selected or excluded after outcomes.  A
systematic deficit or any integrity/resource failure stops for discussion.  If
the systematic-deficit rule is false, V21r may attribute the single-seed contrast
primarily to sampling variability and authorize the separately scoped
multi-coordinate repeat-equivalence mechanism study.

## Freeze and stopping rule

The script, source contract, seed list, metrics, thresholds, and this document are
hash-locked before E0 outcomes are generated.  The audit is run once.  Every
failed gate and the complete seed distribution are published without changing
E0 parameters, geometries, exclusions, thresholds, or seed membership.
