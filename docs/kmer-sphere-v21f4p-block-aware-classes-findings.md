# V21f4p findings: block-aware denoised path classes

Issue: https://github.com/bioinfo-truth/helixatlas/issues/56

## Outcome

V21f4p passed every frozen mechanism-pilot and targeted development gate. It kept
the V21f4o presence result unchanged, moved truth into the top evidence set for
all 38 development H1 cells, and selected exact truth as representative in 34/38.
The four non-exact outputs all remained explicitly `multi_explanation`; none was
reported as a false unique path.

This is a development remediation pass, not an independent accuracy estimate.
The cells and their prior failure modes were already known when the class-ranking
rule was designed. Previously examined internal-validation outcomes remain
diagnostic only, reserved heldout genomes remain sealed, and V21g is not yet
authorized.

```mermaid
flowchart LR
    A[V21f4n: per-event classes] --> B[29/39 H1]
    B --> C[27 truth-class top]
    C --> D[25 exact representatives]
    E[V21f4o: fragment-block presence] --> F[38/39 H1]
    F --> G[32 old truth-class top]
    G --> H[25 exact representatives]
    I[V21f4p: block-aware class ranking] --> J[38/38 H1 truth in top set]
    J --> K[34 exact representatives]
    J --> L[31 multi-explanation / 7 resolved]
```

## Frozen results

| Stage | Top-set truth | Exact representative | Result |
|---|---:|---:|---|
| Four-cell mechanism pilot | 4/4 | 3/4 | pass |
| Nine V21f4o rescues | 9/9 | 7/9 | pass |
| Twenty-nine retained H1 cells | 29/29 | 27/29 | pass |
| All development H1 cells | 38/38 | 34/38 | pass |

Presence remained frozen at 9/10 rescue targets and 29/29 retained calls. The one
unrecovered target still had an empty sphere frontier and never entered identity
inference. Development no-target H1 remained 0/32. Inference used zero reference
candidates, all process controls passed, and peak RSS was 0.315 GiB.

## What changed

V21f4p does not replace the V21f4n denoising classes. It changes how existing
classes are ranked and represented:

1. every raw path member receives its frozen V21f4o molecule-lower-bound block
   net gain;
2. a class score is the maximum score of any member, not the sum of member scores;
3. the class representative is the actual observed member with maximum block
   evidence;
4. classes are ranked by that score;
5. every class within `log(20)` of the leader enters one top evidence-equivalence
   set;
6. if that set contains multiple classes or multiple strings, the output remains
   `multi_explanation`.

Using the maximum is important. A sphere beam may emit many closely related error
paths, but their multiplicity is a search artifact rather than independent
biological evidence. Summing their scores would reward a class merely because it
has more raw variants. Frozen controls confirmed that adding weak members cannot
change the class score or representative.

## Why identity improved

The old denoiser ranked classes using posterior mass inherited from raw path
scoring and selected a depth-leading representative. That discarded the same
within-fragment event linkage that V21f4o had just used to establish presence.

For 37/38 H1 cells, the highest block-evidence path already belonged to the same
old denoised class as truth. Re-ranking those classes therefore restores the
correct evidence hierarchy without changing class membership. In the remaining
cell, truth belonged to a second class only 1.166 log-evidence below the leader;
the fixed top evidence set retained both classes.

The progression on the same 39 completely observable development cells is:

| Endpoint | V21f4n | V21f4o + old denoiser | V21f4p |
|---|---:|---:|---:|
| H1 presence | 29/39 | 38/39 | 38/39 |
| Truth in selected top class/set | 27/39 | 32/39 | 38/39 |
| Exact truth representative | 25/39 | 25/39 | 34/39 |

The final denominator includes the one empty-frontier abstention. Conditional on
the 38 H1 cells, exact representative recovery is 34/38.

## The four non-exact representatives

The remaining truth block ranks were two, two, two, and three. Their leading-path
gaps from truth were 1.166, 1.166, 0, and 0.503 log units. In three cells, truth
and the representative were already members of the same old denoised class. In
the fourth, two classes were retained in the top evidence set.

All four outputs were `multi_explanation`, with top-set member counts of 4, 2, 2,
and 8. The caller therefore says: the observed fragment evidence supports this
small set of path strings, and one is the score-leading representative, but the
short-read evidence does not justify unique exact identity. This is preferable to
choosing truth during development through a truth-aware tie-break that would not
exist in production.

## Uncertainty width

| Quantity | Result |
|---|---:|
| Resolved H1 cells | 7/38 |
| Multi-explanation H1 cells | 31/38 |
| Median top-set member strings | 3 |
| Range of top-set member strings | 1--12 |
| Cells whose top set spans two denoised classes | 2/38 |

Most uncertainty comes from several raw strings inside one denoised class, not
from competition among many unrelated classes. Only two cells required two
denoised classes in the top set. The result therefore narrows the biological
state substantially while preserving exact-string ambiguity where the reads do
not resolve it.

`multi_explanation` does not mean all member strings are equally probable. It
means none falls below the frozen evidence-support boundary strongly enough to
justify exclusion. The representative is a deterministic summary, not a claim of
unique truth.

## Likelihood-support sensitivity

The `0.05` likelihood-ratio floor corresponds to a maximum class gap of
`log(20) = 2.996`. A read-only sensitivity audit found:

| Likelihood-ratio floor | Truth retained in top set |
|---:|---:|
| 0.50 | 37/38 |
| 0.20 | 38/38 |
| 0.05, frozen | 38/38 |
| 0.01 | 38/38 |

Only one cell is sensitive in this range, with truth 1.166 log units below the
leader. The frozen 0.05 setting is conservative; the development data alone do
not calibrate it as a biological 95% credible set. Fresh loci are required to
measure coverage versus set width without reusing these outcomes.

## Process controls and invariants

Deterministic controls verified that:

- block evidence can override an old posterior-mass-leading class;
- near-tied classes remain a multi-explanation top set;
- a class outside the fixed likelihood boundary is excluded;
- duplicating weak beam members does not increase class score;
- every representative is an observed frontier member.

The class API accepts no truth sequence, source label, reference candidate,
fragment start, realized insert, observability value, or permutation null.

## Limitations

- All results come from two development genomes and four loci already used for
  remediation. Nested conditions and seeds are not independent genomes.
- The top-set likelihood floor was designed after observing the development
  failure structure. Its coverage must be measured prospectively.
- Most rescued presence evidence came from one simulated fragment with many
  coherent events. Real systematic errors and chimeric molecules could be more
  adversarial than the current simulator.
- Exact representative recovery is not unique identifiability: 27 of the 34 exact
  representatives still sit in multi-member top sets.
- The empty-frontier repeat cell remains a proposal-search failure and is not
  repaired by class ranking.

## Decision and next step

V21f4p authorizes a separately preregistered fresh-locus validation of the frozen
V21f4o presence plus V21f4p identity stack. The validation should use newly
selected public genomes and newly generated loci, blocked by genome, with outcomes
unseen before the full contract and calls are committed. Primary endpoints should
be:

1. complete-observable H1 sensitivity and no-target specificity;
2. top evidence-set truth coverage and member-count width;
3. exact representative recovery, reported separately from set coverage;
4. single-fragment versus multi-fragment evidence mode;
5. systematic-error/chimera controls and molecule-identity ambiguity;
6. runtime scaling with observed frontier paths, not reference strain count.

Only a fresh validation pass should reopen the decision about V21g qualification.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4p-block-aware-classes-preregistration.md`
- implementation: `helixatlas_path/block_classes.py`
- experiment driver: `kmer_sphere_v21f4p_block_aware_classes.py`
- post-hoc audit: `kmer_sphere_v21f4p_block_aware_classes_attribution.py`
- frozen contract: `results/kmer_sphere_v21f4p_block_aware_classes_contract.json`
- pilot result: `results/kmer_sphere_v21f4p_block_aware_classes_pilot.json`
- development result: `results/kmer_sphere_v21f4p_block_aware_classes_development.json`
- attribution result: `results/kmer_sphere_v21f4p_block_aware_classes_attribution.json`
