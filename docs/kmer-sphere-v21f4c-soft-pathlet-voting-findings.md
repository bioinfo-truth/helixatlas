# V21f4c findings: soft sphere prior and ordered pathlet voting

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4c **fails the frozen development exit rule**. Soft factor admission and
ordered candidate-specific pathlet votes preserve the V21f4b null calibration,
but do not improve exact reconstruction or convert physical pairing into a useful
ranking advantage. Reserved heldout remained sealed, and no weight or threshold
was changed after outcome inspection.

## Frozen result

The selected operating point was `p0.0_r1.0_v0.25_l4.0_m0.0`: no factor prior,
ordered-run weight 1.0, shared-transition weight 0.25, adjusted log Bayes factor
at least 4, and no additional runner-up margin.

| Endpoint | Result | Frozen gate | Pass |
|---|---:|---:|:---:|
| Candidate-complete positives / genomes | 42 / 6 | >=18 / 6 | yes |
| Correct-link genome-macro exact | 9.4% | >=25% | **no** |
| Broken-link exact | 9.4% | descriptive | — |
| Correct-minus-broken exact | 0.0 pp | >=+5 pp | **no** |
| Gapped correct-link exact | 4.2% | >=10% | **no** |
| No-target false alternate | **0/54 (0%)** | <=2% | yes |
| Truth ranked first before threshold | 9.4% | >=23.7% | **no** |
| Exact gain over V21f4b | 0.0 pp | >=+10 pp | **no** |
| Wrong-orientation exact | 7.6% | <=correct | yes |
| Candidate-fragment fairness | 100% | required | yes |
| Deterministic | yes | required | yes |
| Peak RSS | 0.360 GiB | <2 GiB | yes |

All three context non-regression checks passed only as ties. Donor-segment,
substitution, and tandem-repeat correct-minus-broken exact differences were all
zero. The four exact top-ranked truths comprised two donor segments, two
substitution paths, no tandem repeats, three abutting cells, and one wide-gap
cell.

## What the experiment establishes

The conservative parts of V21f4b remain valid. Every candidate sees the same
fragment set, the explicit background and multiplicity correction retain zero
long-path no-target calls, results are deterministic, and memory remains small.
The failed performance is therefore not caused by candidate escape, null
calibration, unstable execution, or an opened heldout.

Soft factor admission fixes the mechanical exclusion diagnosed in V21f4b: 35
truths enter alternate ranking, versus 28 under the hard factor filter. Four
cells still lack a factorizable projection, while three truths are the protected
depth-leading H0 anchor. Among the 35 scored truths, only four rank first, 16 rank
2--5, and 15 rank below fifth. Admission is no longer the dominant boundary;
within-candidate ranking is.

## Post-hoc failure attribution

The diagnostic changed no confirmatory gate.

| Diagnostic | Result | Interpretation |
|---|---:|---|
| Truth with positive shared specific run | 28/35 | truth paths usually contain replicated runs |
| Winning candidate with positive shared run | 30/35 | the same feature is at least as common in winners |
| Median truth-supporting fragments | 5 | evidence is not merely singleton noise |
| Same winner, correct versus broken links | 29/42 | most rankings ignore relinking |
| Truth rank: correct better / worse / tied | 9 / 6 / 20 | weak directional effect, no exact rescue |
| Exact-status changes after link breaking | 0/42 | pair information changes false winners only |
| Correct-arm exact score ties | 19/38 projected cells | broad candidate degeneracy |
| Correct-arm margin <=1 | 32/38 projected cells | thresholds cannot identify one sequence reliably |

The exact-41-mer run is therefore not too sparse. It is insufficiently
discriminative. Generated false paths are also composed of observed local sphere
walks, so they can accumulate long candidate-specific runs and repeated-fragment
support. A run specific relative to a small leave-one-out major basin is not
necessarily strain-specific or globally phase-consistent.

The current pair representation puts the two mate token sets in one fragment row,
but it does not represent the unsequenced interval as an ordered sphere walk.
The run term is evaluated inside each sequenced mate; the shared-transition term
then pools exact pathlets across fragments. Pair order and insert length enter
only through a low-weight best-placement geometry scalar. This explains why
relinking changes 13 winners yet rescues no truth: pair information perturbs the
score without enforcing one joint candidate path.

## Decision and next experiment

Do not widen the present weight grid. The selected factor-prior weight is zero,
all eight core configurations retain the same 9.4% truth-top rate, and half of
projected cells have exact score ties. Further scalar tuning cannot create the
missing joint evidence.

Retain the candidate-fair mixture, background state, sphere projection, and
heldout seal. The next development-only version should test a **joint mate-to-path
interval likelihood**:

1. enumerate compatible R1 and forward-R2 placements on each candidate;
2. marginalize over joint placements using base/quality evidence, FR order, and
   the empirical fragment-length distribution, including repeat-placement
   multiplicity;
3. encode the directed sphere interval between mate anchors and vote for shared
   candidate-specific edges or branch choices across fragments;
4. aggregate overlapping interval votes into a path-consistency score, while
   retaining explicit contradictions and background contributions;
5. require improvement over broken links and preserve 0/54 no-target before any
   robustness or heldout qualification.

This is the concrete sphere-path decomposition still missing from V21f4c: local
read runs identify anchors, while paired fragments constrain which directed path
can connect those anchors. V21g heldout qualification and production use remain
blocked.

## Artifacts

- preregistration:
  `docs/kmer-sphere-v21f4c-soft-pathlet-voting-preregistration.md`
- frozen contract:
  `results/kmer_sphere_v21f4c_soft_pathlet_voting_contract.json`
- complete development rows:
  `results/kmer_sphere_v21f4c_soft_pathlet_voting_development.json`
- post-hoc diagnostic:
  `results/kmer_sphere_v21f4c_soft_pathlet_voting_diagnostic.json`
