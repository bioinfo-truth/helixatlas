# V21j4–V21j5 exact feasibility-sharing findings

## Decision

V21j5 passes every frozen gate and resolves the V21j3 cumulative-computation
boundary on the full development panel. It preserves every preregistered V21j3
per-arm decision and all functional and safety summaries while reducing the
maximum visited filter states from 406,157 to 50,986, below the 200,000 limit.

This is an outcome-informed implementation remediation on already revealed
development data. It authorizes a new genome-disjoint qualification; it is not
an independent generalization result. Reserved heldout data remained sealed.

## Experimental design

The source genome remains the independent experimental unit. Both remedies were
replayed on the exact same six-genome, 72-cell, 144-arm panel as V21j3. Correct
and broken paired links remain within-cell controls, and all functional gates,
resource thresholds, evidence, transitions, and targets were frozen.

V21j4 was run first with one exact whole-requirement-map cache per factor. Its
revealed failure was preserved before V21j5 was preregistered. V21j5 retained
that cache and added one exact suffix oracle per factor, keyed by:

`(coordinate-kmer node, bridge-used flag, factor mask, remaining requirements)`

The value is only a Boolean feasibility result. No approximate equivalence,
eviction, rank pruning, candidate reference, or materialized member path is
used.

## Primary results

| Metric | V21j3 | V21j4 whole-map cache | V21j5 suffix oracle |
|---|---:|---:|---:|
| all frozen gates pass | no | no | **yes** |
| failed gates | filter work | filter work | none |
| maximum visited filter states | 406,157 | 273,030 | **50,986** |
| reduction from V21j3 | — | 32.8% | **87.4%** |
| total visited filter states | 4,559,930 | 4,004,588 | **730,502** |
| arms above 200,000 states | 5 | 3 | **0** |
| maximum simultaneous path frontier | 1,195 | 1,195 | **625** |
| maximum stored carrier objects | 4,879 | 4,879 | 4,879 |
| maximum arm runtime | 2.11 s | 2.00 s | 2.90 s |
| peak RSS | 0.417 GiB | 0.403 GiB | 0.414 GiB |
| per-arm decision equivalence | baseline | exact | exact |
| functional/safety summary equivalence | baseline | exact | exact |

V21j5 recorded 31,546 suffix-cache hits and 730,502 suffix-cache misses. The hit
count is not itself the main benefit: a single hit can avoid recomputing an
entire downstream subgraph. The worst remaining arm was a broken, gapped-wide
donor-segment case from `GCF_032450655.1`, at 50,986 unique suffix states.

## Functional boundary remains unchanged

The computational remedy intentionally changes no biological decision:

- E0 truth is observable in 25 positive cells;
- narrow correct/broken recovery is 72.2%/16.7%, a +55.6-point margin;
- wide correct/broken recovery is 66.7%/33.3%, a +33.3-point margin;
- observable correct recovery is 100% for narrow and wide fragments;
- no-target H1, chimera H1, wrong exact calls, and resource abstentions are zero;
- wide donor-segment recovery remains 66.7% for both correct and broken links.

V21j5 therefore fixes computational redundancy, not the remaining biological
identifiability limit in wide donor segments.

## Interpretation

V21j4 shows that repeated *identical questions* were only part of the cost.
Whole-map caching removes exact duplicate requirement queries, but distinct maps
still traverse mostly identical downstream sphere structure.

V21j5 shares work at the correct quotient granularity: two partial explanations
are computationally equivalent whenever they reach the same sphere coordinate
with the same bridge state, factor coverage, and remaining constraints. The
algorithm now scales with unique reachable suffix states rather than repeatedly
enumerated requirement-map traversals. This is the concrete implementation of
the proposed streaming state quotient; no complete candidate path list is
stored.

The modest runtime increase despite far fewer logical visits reflects Python
recursive memoization and richer cache keys. It remains well within the frozen
10-second gate, but an iterative/topological implementation is a clear future
engineering optimization.

## Next boundary

Freeze a new genome-disjoint qualification before inspecting its outcomes and
replay V21j5 once. That qualification should test the unchanged functional
claims and the newly resolved computational envelope. The known wide-donor
identifiability weakness should remain an explicit stratified endpoint rather
than being tuned on this development panel.
