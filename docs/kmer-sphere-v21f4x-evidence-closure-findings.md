# V21f4x findings: exact evidence-language closure

## Decision

The mechanism worked on the revealed failure set, but the frozen fresh-locus
confirmation failed its two minimum-observability gates.  V21f4x therefore does
not authorize V21g or production use.  This is an underpowered confirmation,
not an observed identity error: the single fresh exact-identity-observable cell
was safely reported as a closed multi-explanation, all 24 controls emitted no
unique identity, and no incorrect unique identity was emitted.

## Implementation

V21f4x replaces rank/history agreement as a completeness claim with an exact
finite-state calculation over the observed sphere.  Each state is

`(sphere node, path length, ordered fragment-trace progress)`.

For every replicated non-major edge and physical-fragment linkage class, dynamic
programming counts compatible entrance-to-exit walks, capped at two.  Zero means
the bounded language is unrepresented, one permits a unique witness, and two
means identity remains intrinsically ambiguous under the observed constraints.
The certificate contains no candidate score, beam rank, history quota,
reference candidate, or permutation null.

A separate diagnostic frontier now reserves a non-dominated partial path for
each evidence-progress signature.  Its ranked output cannot override the exact
language certificate.  Consequently a top-ranked path is evidence only about a
ranking, not proof that alternative sphere walks do not exist.

## Revealed development result

The three V21f4w adaptive failures contained 17, 57, and 35 evidence classes,
including 1, 2, and 1 physical-fragment linkage classes.  The old ranked search
contained truth in only one of the three cells.  The exact language calculation
found multiple compatible full walks for every class in all three cells:

| Cell | Classes / linkages | Truth in ranked frontier | Exact result | Peak product states |
|---|---:|---:|---|---:|
| `GCF_026015565.1_v21f4w_4` | 17 / 1 | no | multi-explanation | 74 |
| `GCF_009494105.1_v21f4w_4` | 57 / 2 | yes | multi-explanation | 128 |
| `GCF_009695805.1_v21f4w_2` | 35 / 1 | no | multi-explanation | 55 |

Thus all three were recovered-or-conservatively-withheld without false unique
identity.  The crucial new information is that two misses were not merely
rank-pruning accidents: their available ordered pair traces still admitted more
than one complete sphere walk.  More search cannot resolve evidence that is not
unique.

Six revealed controls produced zero unique identities.  Five contained no
retained evidence class and were explicitly labeled
`no_replicated_event_evidence`; one chimera contained 17 edge classes and one
linkage class but remained multi-explanation.

## Frozen fresh-locus result

Eight new loci were selected before read simulation: one predicted-high and one
companion locus in each of four genome blocks, all at least 3 kb from V21f4t and
V21f4w loci.  Four nested stress draws and three controls per locus produced 56
cells.

| Endpoint | Result | Frozen gate | Decision |
|---|---:|---:|---|
| High-stratum identity-observable cells | 1 | at least 2 | **fail** |
| Companion identity-observable cells | 0 | at least 2 | **fail** |
| Observable evidence-language closure | 1/1 | 1.00 | pass |
| Incorrect unique identity | 0 | 0 | pass |
| Control unique identity | 0/24 | 0 | pass |
| Rank pruning used by certificate | 0 | 0 | pass |
| Maximum product-automaton states | 79 | at most 4096 | pass |
| Reference candidates | 0 | 0 | pass |
| Deterministic replay | yes | yes | pass |

Only three of 32 positive draws produced any retained event/linkage class.  Of
those, one was jointly path- and presence-observable and two were not.  The one
evaluable cell contained 63 replicated-edge classes and three fragment-linkage
classes; all remained multi-path.  Confirmation runtime was 2.45 seconds total
(0.036-second median) with the exact certificate separated from expensive
ranked enumeration.

## Interpretation

This result supports three conclusions.

1. Rank is not a completeness certificate.  The same observed sphere can have a
   stable top candidate while its evidence-compatible language contains multiple
   full walks.
2. The sphere representation does enable efficient exact inference.  State
   complexity was governed by local nodes and trace-progress combinations, not
   by a catalogue of candidate strains; the observed peak was 128 in development
   and 79 in fresh confirmation.
3. Paired reads compressed the path language but did not collapse it to one in
   these tandem-repeat cells.  This is a legitimate multi-explanation endpoint,
   not a caller error.  Combining multiple pairs into a minimum path-set cover,
   and adding insert-distance intervals, are the next opportunities for stronger
   compression without reverting to arbitrary rank pruning.

The failed confirmation gates are caused by too few jointly observable fresh
draws under 0.5x alternate depth.  The frozen result must not be repaired by
adding seeds after seeing it.  A subsequent preregistered experiment should
enrich *observable linked-event units* prospectively, distinguish empty evidence
from non-empty multi-path closure, and test joint multi-fragment path-set
inference.  Reserved V21g genomes remain sealed.

An integrity-only v2 amendment made the frontier retention key preserve the full
per-trace progress vector and gave empty evidence its own status.  Loci, reads,
gates, and the failed decision were unchanged; details are in
`docs/kmer-sphere-v21f4x-evidence-closure-amendment-v2.md`.
