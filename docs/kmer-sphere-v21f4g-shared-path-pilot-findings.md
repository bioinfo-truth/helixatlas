# V21f4g findings: three-case shared sphere-path pilot

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4g **does not show the preregistered positive signal**, so the experiment
stops after three positive cases and three matched no-target controls. It is not
expanded to the remaining development panel, stage B is not authorized, and
heldout remains sealed.

The pilot separates path existence from path identity. A multi-fragment connected
truth chain exists in 2/3 cases and every correct truth score exceeds its matched
no-target maximum. However, correct pair association improves the truth's relative
candidate position in 0/3 cases, the truth reaches top three in only 1/3, and it
strictly improves over the V21f4f rank in 0/3. The representation can support an
alternate block, but cannot yet identify the exact walk through that block.

## Frozen stage-A result

| Gate | Result | Required | Pass |
|---|---:|---:|:---:|
| Truth top-three under correct links | 1/3 | >=2/3 | **no** |
| Correct better than broken | 0/3 | >=2/3 | **no** |
| No worse than V21f4f | 1/3 | >=2/3 | **no** |
| Strict rank improvement over V21f4f | 0/3 | >=1/3 | **no** |
| Truth chain has >=2 fragments | 2/3 | >=2/3 | yes |
| Truth score exceeds matched no-target | 3/3 | >=2/3 | yes |
| Strong no-target chains | 0/3 | 0 | yes |
| Candidate fairness / deterministic | yes / yes | required | yes |
| Peak RSS | 0.343 GiB | <2 GiB | yes |

The case-level ranks and scores were:

| Context / geometry | V21f4f rank | Shared correct rank | Broken rank | Correct / broken truth score |
|---|---:|---:|---:|---:|
| substitution / abutting | 5 | 9 | 7 | 4.328 / 3.612 |
| tandem repeat / gapped narrow | 1 | 58 | 50 | 1.514 / 1.503 |
| donor segment / gapped wide | 1 | 1 | 1 | 3.958 / 4.042 |

## Interpretation

The null result is not caused by missing all fragment aggregation. Substitution
has six correct-arm fragments in the truth component and donor segment has four;
matched no-target maxima are lower in all three blocks. Thus connected multi-read
support is observable and remains specific in this small challenge.

The failure occurs at candidate discrimination:

- each truth exposes only one observed candidate-specific block;
- the substitution winner exposes two blocks plus a two-sided fragment, so it
  outranks the one-block truth under both correct and broken links;
- the tandem-repeat truth has only one supporting fragment, while the winning
  wrong path has seven under correct links;
- donor truth ranks first in both arms, but broken links receive the higher score.

Specific-block incidence is too coarse. A block can contain several competing
sphere walks, yet the current score treats it as one categorical unit. Overlapping
fragment intervals prove that reads can be placed on one candidate, but do not
measure the base/edge choices that distinguish near-neighbor candidates inside
the same block. This recreates the earlier pattern at a more explicit level:
association evidence is real, while sequence identity remains unresolved.

## Contract amendments

The initial frozen contract selected one donor truth that occupied candidate zero,
which cannot test an alternate-path decoder. Its execution stopped before writing
an outcome. Contract v2 replaced that case by the next eligible unused genome.
The v2 execution then stopped before output because V21f4f structurally abstained
and supplied no comparison rank. Contract v3 predeclared the conventional
`scored alternate count + 1` rank for that condition. Both superseded contracts
remain committed; no scientific result was read before the v3 run.

## Decision

Do not expand this scorer or tune its weights on more cells. Retain the connected
fragment-interval representation and matched-null discipline, but replace block
incidence with competitor-relative directed-edge evidence. The next useful action
is another small, read-only audit on these same three cases: group candidates that
have identical observed edge signatures, then determine whether the truth and
winner are observationally distinguishable. If they are distinguishable, implement
a pairwise nearest-competitor edge/path likelihood. If they are not, the limitation
is data observability and no ranking algorithm should claim an exact sequence.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4g-shared-path-pilot-preregistration.md`
- original contract: `results/kmer_sphere_v21f4g_shared_path_pilot_contract.json`
- amended contracts: `results/kmer_sphere_v21f4g_shared_path_pilot_contract_v2.json`,
  `results/kmer_sphere_v21f4g_shared_path_pilot_contract_v3.json`
- frozen pilot rows: `results/kmer_sphere_v21f4g_shared_path_pilot.json`
