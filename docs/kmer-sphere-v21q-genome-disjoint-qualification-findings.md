# V21q cover-merge genome-disjoint qualification findings

Issue: [#117](https://github.com/bioinfo-truth/helixatlas/issues/117)

## Decision

V21q failed 3 of 44 frozen gates and stops for discussion. The consumed panel,
caller, thresholds, loci, and seed remain unchanged. V21p remains a passing
development result but is not genome-disjoint qualified.

Failed gates:

- narrow correct recovery: 44.4%, below 60%;
- zero compatible-factor extraction abstentions: two arms, above zero;
- no resource unresolved: the same two arms were classified unresolved by the
  conservative merge.

The last label does not indicate computational state exhaustion. Both arms are
the correct/broken versions of one extraction ambiguity; all actual state,
runtime, and memory gates passed.

## What generalized

| Metric | Narrow | Wide | Frozen gate |
|---|---:|---:|---:|
| correct recovery | 44.4% | 88.9% | 60% / 55% |
| broken recovery | 5.6% | 38.9% | descriptive |
| correct-minus-broken | +38.9 points | +50.0 points | +20 / +10 points |
| genome-clustered one-sided p | 0.03125 | 0.03125 | <=0.05 |
| E0 truth-observable cells | 9/18 | 16/18 | 24/36 combined |
| E0-observable correct recovery | 8/9 | 16/16 | genome-macro >=90% |
| no-target H1 | 0 | 0 | 0 |
| chimera H1 | 0 | 0 | 0 |

Overall E0 breadth was 25/36, passing the 24-cell gate. Every genome had 3–5
observable positive cells and 50.0%–83.3% natural correct recovery, passing both
per-genome floors. Pairing margins were positive and significant in both
geometries. Safety remained exact: zero no-target/chimera H1, wrong exact calls,
source reuse, path creation, rank pruning, or reference candidates. Both V21m
isolated-error controls remained unresolved without H1.

## Attribution of narrow recovery

The main narrow failure is upstream observability, not failure after a complete
cover. Only 9 of 18 narrow positive cells admitted the truth at E0, compared with
16 of 18 wide cells. Eight of those nine narrow-observable cells recovered; all
16 wide-observable cells recovered.

The paired simulation used one frozen seed per geometry. Narrow and wide cells
therefore received different stochastic read placements. Mean pair count differed
only modestly (28 versus 30), but truth-edge replication differed strongly. This
result shows that current natural-sampling breadth is not robust enough to
guarantee the frozen narrow absolute-recovery floor, even though conditional
performance on observable evidence remains high.

This is a real qualification failure. It cannot be repaired by lowering the
threshold or selecting another seed after reveal. A subsequent development study
may distinguish geometry from sampling variance using multiple pre-frozen seeds
or an explicitly complete-observable stratum, but this panel remains consumed.

## Attribution of the two abstained arms

Both abstentions came from the same *Campylobacter jejuni* tandem-repeat narrow
cell, symmetrically under correct and broken pairing. E0 proposed one compatible
two-edge sphere factor with edge support two. The cover layer found three
resolution origins:

- one read covered both edges at origin 284;
- another read covered both edges at origin 304;
- one partial placement occurred at origin 274.

No single origin had two distinct supporting reads, so the current implementation
called `incomplete_local_pathlet_cover`. This is not the old V21n missing-spanning-
read error and not state explosion. It is a repeat-coordinate representation
boundary: coordinate-free E0 merged repeated sphere edges across two tandem-copy
positions, while the cover correctly refused to pretend they were one replicated
event.

The likely next representation is a distributed multi-coordinate cover class:
retain the replicated sphere-edge evidence together with its alternative
resolution occurrences, publish neutral denoise jurisdiction, and allow later
paired or coverage opinions to refine copy placement. It must not sum the two
origins into one event or rank one copy prematurely.

## Resource result

- maximum pathlets: 11/256;
- maximum filter states: 99,528/200,000;
- maximum events/relations/observations: 2/2/37;
- maximum cell time: 6.22 seconds;
- peak RSS: 0.511 GiB.

There is no state-size or compute alarm. Automatic issue continuation stops
because the narrow functional gate and repeat-coordinate extraction gate are
algorithm/scientific outcomes requiring review.
