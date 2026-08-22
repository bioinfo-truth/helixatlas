# V21j5 shared-suffix feasibility oracle preregistration

## Question

Can exact suffix-state memoization share DAG work across distinct requirement
maps while preserving every V21j3 path-equivalence decision and bringing maximum
cumulative filter visits below 200,000?

V21j5 follows the revealed V21j4 result, where whole-map caching preserved every
decision and reduced worst-case work by 32.8% but stopped at 273,030 visits. This
is therefore an outcome-informed computational remediation, not a new accuracy
estimate. Source genome remains the independent unit and heldout data stay sealed.

## Frozen change

For each factor within one arm, memoize the exact Boolean suffix state:

`(current coordinate-kmer node, bridge-used flag, factor mask, remaining canonical requirements)`

The oracle explores only the existing observed edges and factor-scoped unresolved
transitions. Different requirement maps may share a suffix only when all four key
components are exactly equal. The cache is destroyed after the factor is merged.

The whole-map V21j4 cache remains in front of the suffix oracle. No thresholds,
opinions, paths, transitions, evidence, null fractions, or targets change.

## Frozen panel and gates

Replay the same six-genome, 72-cell, 144-arm development panel. Require:

- exact equality with V21j3 for every preregistered per-arm decision field;
- exact equality with V21j3 for all functional and safety summaries;
- at least one shared-suffix cache hit;
- maximum cumulative visited filter states at most 200,000;
- all V21j3 stored-state, runtime, RSS, subset, safety, and no-abstention gates;
- zero heldout access, path materialization, rank pruning, or reference candidates.

## Stopping rule

Run once and publish without changing the suffix key or gates. A pass resolves
the V21j3/V21j4 computational boundary and advances the implementation to a new
genome-disjoint qualification. A failure retains V21i3 and motivates a true
multi-opinion block automaton rather than broader caching.
