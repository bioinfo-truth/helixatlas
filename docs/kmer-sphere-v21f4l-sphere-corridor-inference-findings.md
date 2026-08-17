# V21f4l findings: direct paired compression of sphere path space

## Outcome

V21f4l validates the central mechanism without a permutation null: multiple
physical pairs can collapse a large, candidate-free sphere-path frontier. The
deterministic two-bubble process control contracts from 3.00 effective paths and
0.334 top posterior to 1.00 effective path and posterior 1.000.

The real three-case pilot produces the same strong result in substitution and,
most importantly, donor / gapped-wide. Tandem repeat also contracts sharply, but
the joint likelihood concentrates on a near-truth repeat traversal rather than
truth. The frozen contract therefore **does not pass** because truth rank worsens
in one of three blocks. Every other frozen gate passes.

## Direct path-space results

| Mechanism | Active paths | Edge-only effective paths | Paired effective paths | Truth posterior before | Truth posterior after | Truth rank before -> after |
|---|---:|---:|---:|---:|---:|---:|
| substitution / abutting | 64 | 61.051 | 1.000002 | 0.0465 | 0.99999989 | 1 -> 1 |
| tandem repeat / gapped narrow | 32 | 31.101 | 2.213 | 0.0643 | 0.0000154 | 1 -> 12 |
| donor segment / gapped wide | 63 | 57.288 | 1.000001 | 0.0370 | 0.99999993 | 1 -> 1 |

Effective path compression is positive in 3/3 blocks, truth posterior rises in
2/3, and the final best path equals truth in 2/3. The complete all-pair truth
log-Bayes factor exceeds its one-pair value in all three blocks.

## Donor / gapped-wide interpretation

This resolves the ambiguity left by V21f4k. V21f4k asked whether true links beat
one arbitrary broken linkage and found that a chance broken assignment had
plausible inserts. V21f4l instead asks the direct question: after holding the
observed sphere frontier fixed, how much do all physical pairs concentrate the
probability distribution over paths?

For donor / gapped-wide:

- 63 residual paths survive the bounded observed graph frontier;
- edge-only evidence spreads over 57.288 effective paths;
- the true path initially has only 3.70% posterior;
- joint sequence/order/insert likelihood gives truth 99.9999925% posterior;
- the effective path count becomes approximately one;
- truth pair log-Bayes factor is 970.24;
- truth remains rank 1.

The broad insert distribution does not prevent multiple pairs from phasing the
path. An individual corridor is wide, but the product of many fragment likelihoods
leaves essentially one jointly supported traversal. This is exactly the proposed
sphere mechanism and is more relevant than whether one reassignment happens to
have inserts near the library mean.

## Presence remains separate from identity

The active frontier is conditional identity space. It may contain graph paths in a
no-target sample, so pair likelihood alone cannot create presence. V2 carries the
unchanged residual H0/H1 decision before reporting:

- substitution no-target: structurally non-identifiable;
- tandem no-target: structurally non-identifiable;
- donor no-target: H0 sufficient despite five active graph paths.

No no-target produces a pair-supported H1 report. First justify an added path,
then use pairs to resolve which path.

## Tandem-repeat failure

Tandem repeat is not a failure of path-space compression. Effective paths fall
from 31.101 to 2.213. The failure is that the surviving mass is assigned to two
near-truth paths, each differing from truth at two bases. Truth falls from edge
rank 1 to paired rank 12.

| Path | Difference from truth | Residual blocks | Raw edge score | Pair log-BF |
|---|---:|---:|---:|---:|
| paired rank 1 | 2 bases | 2 | 58.695 | 131.365 |
| paired rank 2 | 2 bases | 2 | 58.695 | 131.365 |
| paired rank 3 | 1 base | 1 | 63.945 | 127.401 |
| truth | 0 bases | 1 | 67.445 | 120.298 |

Truth has the strongest raw edge evidence, but the same reads both generate the
frontier and score its paths. In the repeat, observed read errors can be incorporated
into a near-truth traversal and rewarded again by the fragment likelihood. Mean
edge identity removes variant-block length bias, but the paired score lacks an
explicit cost for extra path events and lacks cross-fitted evidence.

The next direct remedy is not a permutation null. It is a separately frozen
leave-fragment-out or cross-fitted column-generation step: fragments that introduce
a residual path event cannot also provide its full validation likelihood. Path
description length must also charge additional residual blocks.

## V1 and v2 audit

V1 produced the biological results above, but posterior underflow made donor
entropy `NaN`, and its no-target reporting omitted the frozen presence-first
boundary. V2 retained v1, changed no model parameter or gate, computed entropy only
over positive mass, and conditioned reports on `h1_added`.

## Resource and boundary results

- reference strain candidates: zero;
- maximum active observed paths: 64;
- maximum expanded states: 35,933;
- peak RSS: 0.354 GiB;
- complete regression suite: 84 tests passed;
- reserved held-out genomes: unopened.

The failed complete gate does not authorize expansion. It establishes that direct
joint pair inference can reduce tens of plausible paths to one in substitution and
donor, while localizing the remaining error to repeat-path regularization.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4l-sphere-corridor-inference-preregistration.md`
- v2 amendment: `docs/kmer-sphere-v21f4l-sphere-corridor-inference-amendment-v2.md`
- implementation: `helixatlas_path/corridor.py`
- v1 contract/result: `results/kmer_sphere_v21f4l_sphere_corridor_inference_contract_v1.json`, `results/kmer_sphere_v21f4l_sphere_corridor_inference_v1.json`
- v2 contract/result: `results/kmer_sphere_v21f4l_sphere_corridor_inference_contract_v2.json`, `results/kmer_sphere_v21f4l_sphere_corridor_inference_v2.json`
