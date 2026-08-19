# V21i symbolic sphere-path automaton pilot findings

Issue: [#107](https://github.com/bioinfo-truth/helixatlas/issues/107)

## Decision

The architecture pilot passes all 16 synthetic checks.  The implementation is
retained as the candidate-free path carrier for V21i, but Issue #107 remains
open: this pilot validates representation and contraction semantics, not the
frozen genome-macro development gates.

No V21g heldout genome was opened.  No reference candidate, rank cutoff, or
candidate strain list was used.

## What changed

`SpherePathEquivalence` represents an ungrouped read multiset as:

- the union of observed, shift-valid k-mer edges;
- canonical entrance and exit states;
- deduplicated read-walk and edge support;
- symbolic ordered-walk constraints;
- symbolic paired-link order and gap constraints.

A read maps directly to its ordered sphere walk.  There is no reference
alignment step.  Adding a constraint does not copy the graph or build a path
list.  Concrete sequences are available only through a lazy iterator at the
reporting boundary; cyclic languages require an explicit maximum traversal
bound.

The existing same-snapshot plugin idea is reproduced for the new carrier.
Every plugin publishes against the same `E0` hashes, the merge order is
canonical, stale opinions are rejected, and the merged language is an
intersection-only subset.

## Pilot result

| Check | Result |
|---|---:|
| Architecture checks | 16/16 pass |
| `E0` states / edges | 7 / 8 |
| Unconstrained A-to-C explanations | 4 |
| Explanations after the B checkpoint | 1 |
| Narrow paired explanations | 1 |
| Wide paired explanations | 4 |
| Graph states after either constraint | 7 |
| Synthetic member count represented by four states | at least 1,000,000 |
| Paths retained in the object | 0 |

Correct and deterministically relinked pairings produced the same
pair-independent membership and state hashes.  A paired constraint applied to
an empty local language remained empty, demonstrating that paired-link cannot
create H1.

The nested fixture passed:

`E_narrow subset-of E_wide subset-of E0`.

The input graph intentionally produced four paths from two observed sequences:
the two observed walks plus two recombinations at shared edges.  This is a
useful result rather than a fixture defect.  The base equivalence class retains
all explanations licensed by local edge evidence; an intervening ordered read
walk then reduced A-to-C to the unique A-to-B-to-C explanation.  A narrow pair
gap selected one member, while the wider gap correctly retained all four.

## Storage interpretation

The persistent size is proportional to observed k-mers, observed edges,
deduplicated walk support, and symbolic constraints.  It is not proportional
to the number of complete paths.  The million-member stress fixture retained
four graph states and emitted only the requested three-path prefix.

Compatibility is decided by a transient graph/filter reachability traversal.
This can still require work proportional to reachable branch/filter states,
but those states are not persisted as candidate paths.  The next resource
audit should measure this transient frontier on real development loci.

## Current boundary

This first implementation does not yet decide which read walks from a mixture
must be hard membership constraints.  `E0` therefore uses the observed edge
union and retains complete read walks as support/provenance; replicated local
evidence classes must decide which walks become contraction opinions.  Making
every read mandatory would be biologically wrong in a multistrain sample.

Tandem-repeat cycles are retained symbolically.  Concrete output currently
requires a maximum edge count; a later repeat plugin should expose copy-number
intervals such as `A -> R^[m,n] -> C` without traversal expansion.

## Next step for #107

Connect the carrier to the existing replicated local-edge/pathlet evidence on
the six development genomes, with mate identity hidden during `E0`
construction.  Then replay correct and broken linkage as paired contraction
opinions and measure the frozen recovery, safety, runtime, RSS, and transient
frontier gates.  A pass would authorize a new genome-disjoint qualification
design; this pilot alone does not.

Machine-readable audit:
[`results/kmer_sphere_v21i_symbolic_path_automaton_pilot.json`](../results/kmer_sphere_v21i_symbolic_path_automaton_pilot.json)
