# V21f5b preregistration: error-aware path-set class before identity selection

Issue: [#82](https://github.com/bioinfo-truth/helixatlas/issues/82)

## Question

Can an exact sphere-path caller prevent one physical fragment from certifying a
wrong unique strain while still allowing replicated depth evidence to converge
an initially non-unique path or path-set class?

## Frozen inference order

1. Build the exact minimum path sets for the full observed evidence.
2. Group every compatible linkage class supported exclusively by the same
   physical fragment. For each such fragment, remove all of its exclusive
   linkage obligations together and recompute the exact minimum path sets.
3. Define the error-aware hypothesis class as the union of the baseline and all
   leave-one-fragment-out minimum path sets. This class is the primary
   structural result, not a fallback from a prior unique call.
4. Rank the path sets within each admissible state by the frozen sum of their
   multiplicity-adjusted event-depth MAD values. A state with more than one
   explanation resolves only when its best explanation has at least three event
   depths and a MAD margin of at least 0.5.
5. Emit a unique strain or unique strain combination only if every admissible
   state resolves to the same path set. Otherwise emit the error-aware
   equivalence class. An unlinked state may contribute candidates but cannot
   certify a unique identity.

Artifact-aware alternate presence remains an independent prerequisite. The
procedure does not remove replicated edge events, change presence scoring, use
source labels, query a reference candidate panel, or use a permutation null.

## Revealed replay

Replay the exact V21f5a pair multisets. The known false unique must cease to be
unique and its reported class must contain the truth. No new incorrect unique,
control H1, control unique, identity leak, or resource-bound failure is allowed.
Prior correct calls are reported separately as stable unique versus
truth-containing equivalence; a demotion is not counted as a false negative if
the truth remains in the class.

## Fresh blocked confirmation

Use four genomes absent from prior V21 contracts, two geometry-only loci per
genome, and two fixed positive conditions:

- `singleton_sensitive`: 8-copy interrupted path, 1.0x alternate depth,
  220-bp insert, constant quality;
- `wide_linkage`: 8-copy interrupted path, 2.0x alternate depth, 420-bp insert,
  cycle quality.

Each genome-locus-condition has two nested technical seeds. Each locus also has
one no-target, systematic-cycle-error, and heterogeneous-chimera control. Locus
selection uses reference geometry only; no reads or caller outcomes enter the
selection. Fresh read outcomes remain unopened until the contract, source
hashes, gates, and stopping rule are frozen.

Primary outcomes are observable H1 recovery, truth retained in the reported
class, correct stable unique recovery, incorrect unique count, hypothesis-class
expansion, singleton-fragment exercise, and control specificity. Technical rows
are not treated as independent biological replicates; macro rates use
genome-locus-condition units. Any failed frozen gate is reported without
post-outcome repair. Reserved V21g heldout accessions remain sealed.
