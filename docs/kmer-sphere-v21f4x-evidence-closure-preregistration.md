# V21f4x evidence-closure preregistration

Issue: https://github.com/bioinfo-truth/helixatlas/issues/72

## Question

Can finite observed specific-edge and physical-fragment linkage classes replace
adjacent history-rank stability as the search certificate at repeat-rich sphere
reconvergences?

## Frozen mechanism

The caller constructs the observed order-21 de Bruijn sphere, selects the
maximum-depth major entrance-to-exit walk, and retains replicated non-major
edges supported by at least two physical fragments.  A fragment-linkage class
is an ordered trace of at least two such edges from one read pair.  No truth,
reference candidate, source label, or permutation null enters these classes.

For every class, an exact dynamic program traverses the product of sphere node,
path length, and ordered-trace progress.  Counts are capped at two because the
decision only needs zero, one, or multiple compatible complete walks.  This
certificate uses no score, rank, beam, or history quota.  A bounded ranked
frontier separately preserves a non-dominated state for every observed
evidence-progress signature; it is diagnostic and cannot turn a multiple path
language into a unique identity.

Exact identity is allowed only when all fragment-linkage classes individually
have one compatible path and those paths are identical.  Otherwise a closed
language is reported as `evidence_closed_multi_explanation`; an unrepresented
class or exceeded explicit bound is `search_incomplete_ambiguous`.  Existence
evidence and exact identity are separate endpoints.  Exact-identity evaluation
uses `path_observable AND presence_observable`; presence-only cells are not
counted as exact-identity failures.

## Development boundary

Development is limited to the three revealed V21f4w adaptive cells and six
revealed controls (two per control type).  Success means all three failures are
either recovered exactly or conservatively withheld, no incorrect unique
identity is emitted, controls emit no unique identity, and reference candidate
count is zero.

## Fresh confirmation

After development, select two new loci per each of the four V21f4t accessions,
blocked within genome: one predefined high-reconvergence 6-base motif and one
10-base companion.  Exclude every V21f4t and V21f4w locus by at least 3 kb.
Generate four nested technical read draws for the fixed stress condition
(8-copy interrupted repeat, 0.5x alternate, insert 220, constant quality) and
one no-target, systematic-error, and chimera control per locus.  Locus
selection may use only reference sequence and predefined alternate geometry;
read outcomes and caller outcomes are unavailable until the contract is
frozen.

The confirmation must contain at least two path-and-presence-observable cells
in each geometry stratum.  All such cells must obtain a closed evidence
language, every exact identity emitted must equal truth, controls must emit no
exact identity, the product automaton must remain below 4096 peak states, all
reference candidate counts must be zero, and replay must be deterministic.
These gates validate closure behavior, not production sensitivity.  V21g stays
sealed.
