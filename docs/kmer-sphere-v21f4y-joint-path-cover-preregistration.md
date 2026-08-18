# V21f4y joint path-cover preregistration

Issue: https://github.com/bioinfo-truth/helixatlas/issues/74

## Question and estimand

Can multiple physical fragments jointly compress the observed k-mer sphere into
a unique minimum set of added strain paths, while paired-mate insert intervals
reject geometrically impossible explanations?  Exact-identity performance is
evaluated only where truth is both path-observable and presence-observable.

## Frozen mechanism

The inference input is reads, base qualities, entrance/exit nodes, and the
library insert distribution.  Truth, references, source labels, simulated
coordinates, and permutation nulls are excluded.

The caller first finds the depth-leading major path and builds replicated
non-major event classes.  A physical fragment supplies ordered specific traces;
if only one mate crosses a specific event, the other mate contributes an
observed corridor anchor.  Two-mate constraints must have an exact candidate
placement within three insert standard deviations.

Every exact-length entrance-to-exit walk in the observed corridor is enumerated
without scoring, rank, or beam pruning under explicit visit, 4096 completed-path,
and 100,000 partial-state bounds.  The universe for exact set cover contains all
replicated event classes plus every structurally compatible fragment-linkage
class.  Linkage classes incompatible with every fully enumerated path are
recorded as structural artifacts rather than silently discarded.  Breadth-first
dynamic programming finds the minimum number of paths covering the universe and
counts optimal identity sets, capped at two.  A unique identity is structural
only; biological H1 emission remains subject to the existing artifact/presence
layer.

## Revealed development

Development is limited to the three V21f4w adaptive failures, the eight revealed
V21f4x loci under a prospectively chosen 2.0x alternate/insert-220 condition,
and six revealed controls.  It must produce no incorrect unique identity in the
joint path-and-presence-observable stratum, no control unique path set, at least
two correct unique identities, no rank pruning, and zero reference candidates.

## Fresh confirmation

Select one new predicted-high 6-base-repeat locus and one new companion
10-base-repeat locus in each of the four revealed non-V21g genomes.  Each must be
at least 3 kb from every V21f4t, V21f4w, and V21f4x locus.  Locus selection uses
only reference/predefined-alternate geometry before reads are drawn.

At every locus generate four nested technical draws of the fixed 8-copy
interrupted, 2.0x alternate, insert-220, constant-quality condition, plus one
no-target, systematic-error, and chimera control.  Genome by locus is the unit;
technical seeds are repeated measurements, not independent loci.

Development yielded 3/7 correct unique-path sets and 5/7 optimal witnesses
containing truth.  Before selecting or simulating fresh loci, the confirmation
floors are fixed slightly below those revealed estimates.  Frozen gates require
at least four identity-observable cells per geometry stratum, at least 0.40
correct unique-path-set recovery and 0.70 truth inclusion
in an optimal witness among identity-observable cells, zero incorrect unique
identity, zero control unique identity, no exceeded enumeration/cover bound,
deterministic replay, peak RSS at most 2 GiB, and zero reference candidates.
Failure freezes the result without seed, depth, threshold, or locus repair.
Passing is mechanism evidence only; V21g remains sealed.
