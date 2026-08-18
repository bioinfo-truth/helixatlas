# V21f5c preregistration: quality-weighted raw-cycle error likelihood

Issue: [#84](https://github.com/bioinfo-truth/helixatlas/issues/84)

## Mechanism

Candidate-aligned event cycles are not a valid correlated-error diagnostic in a
tandem repeat: a few raw errors can change repeat-phase alignment and generate
many apparent path-coordinate events. V21f5c therefore decomposes the existing
candidate-versus-major placement likelihood on the original mate/cycle axis.
Each positive per-base log-likelihood gain is weighted by its reported base
quality and aggregated across physical molecules.

A candidate is compatible with a correlated cycle error when one three-cycle
window explains at least 50% of its positive candidate-versus-major gain. Such a
candidate cannot support presence H1. The window location is scanned rather than
fixed. Genomic-coordinate replication, paired-fragment geometry, V21f5b
hypothesis classes, and the independent presence-before-identity order remain
unchanged.

The 50% boundary encodes the structural claim that one local cycle-error process
explains the majority of positive evidence. It is not chosen as the empirical
midpoint between development groups.

## Revealed development

Replay every V21f5b pair multiset exactly. The sole systematic-error H1 must be
suppressed. All eight identity-observable positive H1 calls and their truth
reports must be retained; no new control H1, incorrect unique, identity leak, or
resource failure is allowed. Report the full positive/control gain-fraction
distributions rather than only the thresholded calls.

## Fresh technical-seed confirmation

If development passes, select one locus from each of the four V21f5b genomes by
an accession-order rule that alternates predicted-high and companion geometry.
Use two new technical seeds nested within each genome-locus block. Each block
contains:

- a two-strain 8-copy interrupted positive at 2x alternate depth, 220-bp insert,
  constant quality;
- a no-target control;
- a systematic-cycle-error control affecting 25% of fragments;
- a heterogeneous-chimera control.

The systematic error window is frozen per cell from starts 25, 65, or 105, each
covering three cycles. This tests window-location generality. The caller does not
receive sample type, error window, truth, source labels, fragment origin,
observability, reference candidates, or a permutation null.

The experimental unit is genome-locus; technical seeds are nested repeats.
Primary gates require target-mechanism exercise, retention of presence-observable
positive H1, zero control H1/unique and observable incorrect unique, deterministic
bounded execution, and zero reference candidates. Any failed gate is frozen
without post-outcome repair. This technical confirmation does not open V21g or
replace a future fresh-genome validation.
