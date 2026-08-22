# V21o observed path-cover mechanism findings

Issue: [#115](https://github.com/bioinfo-truth/helixatlas/issues/115)

## Decision

V21o passed all 20 frozen gates. The invalid complete-read criterion is replaced
for linear factors by an auditable cover of coordinate-lifted read pathlets. The
result authorizes designing a full development integration replay; it is not a
qualification result.

The first frozen invocation stopped before reading any target outcome because a
pathlet dataclass was not JSON serializable. The original freeze commit
`ef0908c` remains in history. Audit-only commit `226009a` converted the pathlet
to a dictionary, recorded the failed attempt in the renewed contract, and
changed no algorithm, fixture, or gate.

## Main result

| Positive component | Factor edges | Complete spanning reads | Pathlet states | Minimum support per edge |
|---|---:|---:|---:|---:|
| GCF_009 donor, narrow | 70 | 0 | 7 | 2 |
| GCF_051 donor, narrow | 70 | 0 | 7 | 2 |
| GCF_009 substitution, narrow | 50 | 0 | 6 | 2 |
| GCF_949 substitution, wide | 50 | 0 | 4 | 2 |

Every component had exactly one complete coordinate-consistent cover, produced
one extracted event, and had zero extraction abstentions. This directly
demonstrates that a replicated factor can be reconstructed from sparse partial
reads without any read spanning the factor.

The stored state is the observed evidence itself: only 4–7 pathlets were needed
for 50–70-edge factors. Maximum case runtime was 1.53 seconds, and peak RSS was
0.459 GiB. No entrance-to-exit path, read subset, or candidate strain list was
materialized.

## Controls

- Removing the three pairs observing the midpoint of the first donor factor
  changed its state to `incomplete_local_cover`, produced no event, and emitted
  an explicit `incomplete_local_pathlet_cover` abstention.
- Two independently complete origins remained two cover explanations. The
  implementation did not choose or rank either origin.
- The 48-edge nonlinear tandem-repeat factor remained
  `nonlinear_multi_explanation`; it was not forced into a linear bubble.
- Exact read duplication, input reversal, pair-label renaming, and correct versus
  broken pairing left local cover semantics unchanged.
- Both V21m Q27 isolated-error controls still produced one unresolved denoise
  opinion and no presence-supported relation.

## Interpretation

The V21n loss was caused by the extractor, not missing evidence. E0's actual
statement—each factor edge has replicated read support—is sufficient to form a
continuous local cover when those reads agree in resolution coordinates. The
stronger requirement that two reads each contain the full factor discarded valid
evidence and is now retained only as a legacy contract input, not as an
extraction rule.

Paired links were unnecessary for local reconstruction and were absent from the
cover state. This supports the intended plugin ordering: local sphere traversal
first establishes resolution; paired links can later refine already existing
cover explanations.

## Remaining boundary

V21o intentionally does not collapse nonlinear repeat components or multiple
coordinate covers to one event. Full development integration must carry these
multi-explanation classes through the common merge without treating them as a
resource failure or silently converting them into biological presence. The next
study should freeze that merge policy and replay all development cells while
preserving the V21j5 path digest, no-target safety, and zero path creation.
