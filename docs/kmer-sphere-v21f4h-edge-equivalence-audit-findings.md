# V21f4h findings: observed directed-edge equivalence audit

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4h finds the first clear candidate-identity signal in the three frozen
V21f4g cases: truth and its fixed competitor are edge-separable in 3/3 correct
arms, observed directed-edge evidence favors truth in 3/3, and truth-exclusive
edges occur in at least two independent fragments in 3/3. Correct association
strengthens the truth-versus-competitor preference in 2/3.

The frozen audit nevertheless **fails its joint authorization rule** because the
one structurally evaluable matched no-target comparison also contains replicated
exclusive edges on both candidates. An edge ranker is therefore not implemented,
no cases are added, and heldout remains sealed.

## Frozen result

| Gate | Result | Required | Pass |
|---|---:|---:|:---:|
| Edge-separable positives | 3/3 | >=2/3 | yes |
| Truth favored | 3/3 | >=2/3 | yes |
| Replicated truth-exclusive evidence | 3/3 | >=2/3 | yes |
| Correct preference stronger than broken | 2/3 | >=1/3 | yes |
| Strong evaluable no-target comparisons | 1/1 | 0 | **no** |
| Candidate fairness / deterministic | yes / yes | required | yes |
| Peak RSS | 0.335 GiB | <2 GiB | yes |

Weighted observed-exclusive-edge masses were:

| Context / geometry | Truth | Competitor | Correct delta | Broken delta |
|---|---:|---:|---:|---:|
| substitution / abutting | 83.61 | 22.18 | **+61.43** | +57.47 |
| tandem repeat / gapped narrow | 158.95 | 140.11 | **+18.84** | +28.07 |
| donor segment / gapped wide | 315.13 | 282.13 | **+33.00** | +31.64 |
| donor no-target top / runner | 77.28 | 77.02 | **+0.27** | — |

The substitution truth has all 21 exclusive directed edges and all 22 exclusive
edge transitions replicated, carried by 17 fragments; its competitor's exclusive
tokens occur in only one fragment and never replicate. Tandem repeat is harder:
both paths have many replicated exclusive edges, but truth evidence spans 17
fragments versus seven for the competitor. Donor truth spans 28 fragments versus
18 for the competitor.

## Interpretation

V21f4g's block representation hid real information. Reads do contain the exact
directed edges needed to distinguish truth from the previously winning wrong
candidate. The failure was therefore algorithmic resolution, not natural
observational equivalence, in all three audited cases.

The evidence is primarily within-read edge identity rather than pair geometry.
Truth and competitor have identical compatible-fragment counts in every positive
arm, and their mean conditional-linkage values are nearly identical. Breaking mate
links changes the fragment aggregation enough to strengthen the correct contrast
in substitution and donor, but makes the tandem-repeat contrast larger rather than
smaller. Paired linkage is not yet the candidate discriminator here.

The no-target failure has an important nuance. Both no-target candidates have
strong absolute replicated-edge evidence, so absolute support cannot establish a
second strain. Their relative margin is only +0.27, versus +18.84 to +61.43 in the
three positives. This suggests a candidate-relative edge **margin** may provide the
needed reporting boundary, but that claim is post-hoc and cannot repair the frozen
gate.

## Decision

Retain exact 21-mer directed-edge and 22-mer transition evidence as the preferred
candidate-identity representation. Reject absolute replicated-edge presence as a
strain call and do not yet implement the ranker.

The next experiment should be null-first and remain small: apply each positive's
fixed truth/competitor path pair to all three matched no-target read sets, including
the two controls whose own candidate generators were empty. Freeze a relative
edge-margin statistic and require every positive margin to exceed its matched null
envelope while preserving the correct-versus-broken diagnostic. Only a pass may
authorize a competitor-relative edge ranker on these same cases; broader positive
development and heldout remain closed.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4h-edge-equivalence-audit-preregistration.md`
- contract: `results/kmer_sphere_v21f4h_edge_equivalence_audit_contract.json`
- audit rows: `results/kmer_sphere_v21f4h_edge_equivalence_audit.json`
