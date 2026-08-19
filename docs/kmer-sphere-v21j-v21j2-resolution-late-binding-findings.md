# V21j--V21j2 resolution-first late-binding findings

## Decision

V21j2 passes the frozen, outcome-informed mechanism-remediation panel and should
advance to a full development replay. V21i3 remains the qualified development
baseline until that replay passes; V21j2 is not held-out evidence and does not
yet justify caller promotion.

## What was implemented

Reads are lifted from sphere k-mers to `(relative position, k-mer)` states before
mate identity is used. Maximal observed runs form local resolution blocks. Short
missing intervals are stored once as unresolved transition classes containing
their endpoints, span, and theoretical path multiplicity. Thus the same k-mer in
different tandem-repeat copies remains distinct, and all carrier moves advance
through a coordinate DAG.

Replicated local factors remain pair-independent. Each event-bearing pair then
publishes an independent relation between two observed pathlets and a fragment
gap interval. The merger jointly refines the same E0; it cannot add carrier
state or path members. A complete path set is never materialized.

## Frozen panel results

| Boundary | V21j | V21j2 |
|---|---:|---:|
| predefined positive truth in E0 | 2/3 | 3/3 |
| predefined positive truth after correct links | 2/3 | 3/3 |
| prior resource-failure arms unresolved | 8/8 | 0/8 |
| four resource units, correct truth retained | 0/4 | 4/4 |
| four resource units, broken truth retained | 0/4 | 0/4 |
| matched no-target source genomes with local H1 | 0/4 | 0/4 |
| 50-edge artifact exact truth admitted | 0/1 | 0/1 |
| maximum stored nodes + edges + transition classes | 3,700 | 3,700 |
| maximum arm runtime | 1.66 s | 1.57 s |

Every V21j2 output was certified as an E0 subset. Pair plugins changed no carrier
state, no reference candidate or rank pruning was used, and no complete path set
was materialized. The maximum stored representation is 92.2% below the previous
47,153 transient-state reference bound.

## Why V21j failed and V21j2 passed

V21j's carrier was already compact. Its remaining failure came from expanding a
tandem-repeat factor into the Cartesian product of all possible coordinate
assignments for every factor edge. The four predefined difficult units exceeded
the 4,096-map limit even though the graph itself contained only 2,162--3,308
stored objects.

V21j2 removed that expansion. A factor stays as a symbolic sphere-edge set, and
the DAG traversal accumulates a bit mask of factor edges actually encountered.
Paired pathlets add coordinate requirements to the same traversal. This changed
no evidence threshold, bridge rule, target, or gate. The result supports the
central architectural claim: state size should depend on observed resolution
and unresolved transitions, not on the number of complete path explanations.

## Important interpretation boundary

The three predefined bridge-positive cells do not demonstrate added pair
discrimination: correct and broken links both retained exact truth in 3/3. Their
result establishes carrier completeness and safe late binding, not that mate
identity was informative in those cells.

The paired signal is clear in the four former resource-failure tandem-repeat
units: correct links retained truth in 4/4, while broken links retained it in
0/4. This is promising but outcome-informed and uses only four source genomes.

The 50-edge artifact contains a compatible local non-major factor, so local H1
is not globally absent; the narrower safety result is that its exact alternate
truth path remains outside the bounded-transition equivalence class. Presence
and exact identity must therefore remain separate outputs.

## Next experiment

Run the complete development panel with the V21j2 symbolic factor traversal.
Freeze separate gates for local-E0 observability, correct-versus-broken recovery,
no-target H1, exact artifact exclusion, resource abstention, runtime, and stored
state. Do not open the reserved heldout accessions. If the full replay passes,
the next engineering task is to replace the still-explicit list of pair-pathlet
requirement maps with a block-relation automaton and test plugin-order
invariance under local, denoise, and paired opinions.
