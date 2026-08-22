# V21j3 full-development replay findings

## Decision

V21j3 fails one of 21 frozen gates and therefore does not replace V21i3 as the
qualified development baseline. All functional, safety, stored-state, runtime,
and memory gates pass. The only failure is cumulative filter work: one arm
visited 406,157 path-filter states across repeated feasibility queries, above the
frozen 200,000 limit.

This is a revealed full-development replay over six source genomes, not an
independent generalization result. Reserved heldout accessions remained sealed.

## Primary results

| Metric | V21i3 baseline | V21j3 | Change |
|---|---:|---:|---:|
| truth-observable positive cells | 22 | 25 | +3 |
| narrow correct recovery | 66.7% | 72.2% | +5.6 pp |
| narrow broken recovery | 11.1% | 16.7% | +5.6 pp |
| narrow correct-minus-broken | 55.6 pp | 55.6 pp | 0 |
| wide correct recovery | 55.6% | 66.7% | +11.1 pp |
| wide broken recovery | 22.2% | 33.3% | +11.1 pp |
| wide correct-minus-broken | 33.3 pp | 33.3 pp | 0 |
| observable correct recovery | 100% / 100% | 100% / 100% | unchanged |
| no-target / chimera H1 | 0 / 0 | 0 / 0 | unchanged |
| resource-unresolved arms | 0 | 0 | unchanged |

V21j3 expands representational breadth without improving the aggregate pairing
margin. Every newly recovered macro contribution is matched by a corresponding
increase under broken links. This does not negate the V21j2 four-unit mechanism
signal, but it shows that the current paired opinion is not more discriminative
over the full development distribution.

## Context structure

Narrow recovery remains strongest for substitutions (83.3% correct, 16.7%
broken, +66.7 points). Donor and tandem-repeat contexts each retain a +50-point
margin.

Wide tandem repeats retain the cleanest pair signal (66.7% correct, 0% broken,
+66.7 points). Wide substitutions retain +33.3 points. Wide donor segments are
the principal identifiability boundary: correct and broken are both 66.7%, so
the present pathlet/fragment opinion contributes no net discrimination there.

## Resource interpretation

The persistent representation is compact:

- maximum lifted nodes: 706;
- maximum observed edges: 716;
- maximum unresolved transition classes: 3,536;
- maximum combined stored objects: 4,879;
- maximum simultaneous path frontier: 1,195;
- maximum requirement-map frontier: 76;
- peak RSS: 0.417 GiB;
- maximum arm runtime: 2.11 seconds.

The failed 406,157 value is cumulative work, not simultaneous state. The merger
checks many similar requirement maps by rerunning nearly the same factor-aware
DAG traversal. Five correct arms exceed 200,000 visited states; the maximum is a
narrow tandem-repeat cell from `GCF_026015265.1`. The data structure has avoided
member-path explosion, but the feasibility oracle is not yet sharing work across
paired opinions.

## Scientific interpretation

The replay supports three architectural claims:

1. coordinate-lifted sphere equivalence safely increases E0 breadth;
2. symbolic factor masks eliminate the previous bridge resource abstentions;
3. late-bound pair plugins preserve subset semantics and no-target safety.

It does not support a claim that the new pair representation improves overall
strain discrimination. The unchanged correct-minus-broken margins and the wide
donor equality show that fragment opinions need a sharper relational summary,
not earlier application or more permissive path generation.

## Next remediation

V21j4 should preserve every V21j3 decision and replace repeated per-map
feasibility calls with one memoized block-relation automaton. A state should be
keyed by coordinate block, factor mask, bridge-use flag, and the canonical set of
pair opinions satisfied so far. Equivalent requirement prefixes should share one
suffix computation. The frozen target is to keep V21j3 membership hashes and all
functional metrics unchanged while reducing maximum cumulative visited states to
at most 200,000.

Only after that computational equivalence test passes should the implementation
be considered for a new genome-disjoint qualification.
