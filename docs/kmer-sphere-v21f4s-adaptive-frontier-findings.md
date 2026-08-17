# V21f4s findings: saturation-triggered adaptive fragment frontier

## Decision

V21f4s passed every frozen gate.  A 512-to-768 adaptive expansion triggered on
only three of 91 instances, recovered all three V21f4r frontier misses, preserved
all prior positive-retention checks, and emitted no H1 or false unique calls in
48 newly generated controls.  This authorizes a separately frozen fresh-locus
validation of the complete adaptive proposal-plus-presence mechanism.  It does
not open V21g and is not a prospective performance estimate.

## Frozen result

| Endpoint | Result | Gate | Decision |
|---|---:|---:|---|
| Known beam-pruned truth recovered | 6/6 | 6/6 | pass |
| Prior truth frontier retained | 36/36 | at least 34/36 | pass |
| H0 label-swap truth in component set | 1/1 | 1/1 | pass |
| Prior multi-fragment H1 retained | 22/22 | at least 11/22 | pass |
| Old single-fragment evidence promoted to H1 | 0/29 | 0 | pass |
| Fresh no-target H1 | 0/16 | 0 | pass |
| Fresh systematic-error H1 | 0/16 | 0 | pass |
| Fresh heterogeneous-chimera H1 | 0/16 | 0 | pass |
| Fresh-control false unique | 0/48 | 0 | pass |
| Unsaturated expansions / saturated non-expansions | 0 / 0 | 0 / 0 | pass |

The positive development subset contained 43 genome/locus/sample instances:
29 reached artifact-aware H1 and 14 remained explicitly
`molecule_or_cycle_ambiguous`.  All 29 H1 instances retained truth in the final
component set.  Of those, 28 contained truth in the residual frontier and the
remaining instance was the anticipated H0/H1 label swap repaired by the
symmetric component representation.  All 14 ambiguous positives had truth in
the frontier; their ambiguity is a presence-evidence limitation, not a search
miss.

## What the adaptive trigger did

The initial 512-state frontier was unsaturated in 88/91 instances, so those
instances ran once.  Exactly three instances reached the 512-state cap and all
three automatically reran at 768.  Their selected peaks were 597, 626, and 757,
with 8, 11, and 19 complete frontier paths respectively.  Each recovered its
truth path, became artifact-aware H1, and produced a multi-component result.

This is stronger evidence than simply setting a globally wider beam.  The
decision to spend more search is made from the search process itself, before and
without knowing which path is correct.  The result also supports the V21f4r
attribution: those three misses were caused by a tight search bound, not missing
observations or a weak downstream presence rule.

## Artifact controls

The presence layer remained unchanged.  Fresh control outcomes were:

- no-target: 14 `h0_sufficient`, 2 non-identifiable;
- fixed-cycle systematic error: 15 `molecule_or_cycle_ambiguous`, 1
  non-identifiable;
- heterogeneous chimera: 12 `h0_sufficient`, 4 non-identifiable.

None was called H1.  In particular, repeated edge evidence confined to a single
molecule/cycle pattern remains representable as an alternative path proposal but
does not become proof of a biological strain.

## Resource cost

The run expanded 368,572 states in 12.38 seconds and peaked at 0.339 GiB RSS.
V21f4r expanded 265,600 states in 10.10 seconds and peaked at 0.325 GiB.  The
adaptive confirmation therefore paid the extra search cost only in three
saturated cases; mean per-instance runtime was 0.496 seconds for expanded cases
and 0.124 seconds otherwise.  The selected frontier never exceeded 768 retained
states and no reference candidates were enumerated.

## Interpretation and boundary

V21f4s closes the specific V21f4r engineering defect: an otherwise informative
fragment-coherent path could be pruned at the fixed 512-state frontier.  It also
preserves the conceptual separation central to the caller:

1. sphere-path search proposes physically coherent explanations;
2. independent fragment/event structure decides whether an added path is
   biologically supported;
3. an H0-inclusive component set avoids treating major/minor labels as identity.

The 6/6 recovery is a development confirmation on already revealed failures and
must not be reported as a prospective sensitivity estimate.  The next experiment
should freeze new genomes/loci and all thresholds before materialization, then
measure complete-observable recall, component-set identity, ambiguous-call rate,
and matched artifact specificity.  V21g remains sealed until that prospective
gate passes.

