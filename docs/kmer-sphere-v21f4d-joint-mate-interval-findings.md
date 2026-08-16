# V21f4d findings: joint mate-to-path interval likelihood

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4d **fails the complete frozen development exit rule**, but crosses an
important ranking boundary. Quality-aware joint read placement raises exact
recovery from 9.4% to 21.3%. Broken links rise further to 23.7%, however, proving
that most of the gain is additive read-to-candidate alignment rather than physical
pair linkage. Reserved heldout remained sealed and no outcome-dependent repair was
made.

## Frozen result

The selected operating point was `j2.0_i0.0_l4.0_m0.0`: joint-placement
likelihood weight 2, interval/block vote weight 0, adjusted log Bayes factor at
least 4, and no runner-up margin. The zero interval weight is itself informative:
adding the frozen 0.5 interval vote reduced exact recovery to 18.9%.

| Endpoint | Result | Frozen gate | Pass |
|---|---:|---:|:---:|
| V21f4c `0/0` process control | 9.4%, 0/54 null | exact reproduction | yes |
| Candidate-complete positives / genomes | 42 / 6 | >=18 / 6 | yes |
| Correct-link genome-macro exact | **21.3%** | >=20% | yes |
| Gain over V21f4c | **+11.9 pp** | >=+7.5 pp | yes |
| Broken-link exact | 23.7% | descriptive | — |
| Correct-minus-broken exact | **−2.4 pp** | >=+5 pp | **no** |
| Truth-top gain over V21f4c | +11.9 pp | >=+7.5 pp | yes |
| Gapped correct-link exact | 4.2% | >=10% | **no** |
| Gapped correct-minus-broken | −4.2 pp | >=0 | **no** |
| No-target false alternate | **0/54 (0%)** | <=2% | yes |
| Winner compatible-pair gain | −0.1 pp | >=+5 pp | **no** |
| Wrong-orientation exact | 7.6% | <=correct | yes |
| Candidate-fragment fairness | 100% | required | yes |
| Deterministic | yes | required | yes |
| Peak RSS | 0.363 GiB | <2 GiB | yes |

Donor-segment and substitution correct-minus-broken exact were both zero. Tandem
repeat regressed by 5.6 points, so context non-regression also failed.

## What was learned

The quality-aware placement term solves part of the former cosine-ranking problem.
Nine of 42 cells rank truth first with correct links, compared with four in
V21f4c, and genome-macro exact more than doubles. The process control reproduces
V21f4c exactly and no-target remains zero, so this is a real ranking gain rather
than candidate drift or relaxed calibration.

It is not yet a pair gain. Broken links rank truth first in 11 cells. Of the six
correct-versus-broken exact-status changes, only two favor correct links and four
favor broken links. The selected winner's mean compatible-fragment fraction is
about 9% in both arms. Pair relinking changes 22/42 winning sequences but does not
prefer the physical linkage.

The cause is a score decomposition error. The current `joint` term contains two
large quality-aware mate alignment components plus a fragment-length component.
The alignment components remain valid after R2 rotation and dominate the score.
A linkage statistic must instead compare the joint placement likelihood with an
independent-mate null:

`linkage LLR = log P(R1,R2 | candidate, FR, insert) - log P(R1 | candidate) - log P(R2 | candidate)`.

The marginal mate-alignment gain should be retained as a separate candidate score;
it must not be presented as pair evidence.

## Why the interval vote did not activate

No winning candidate in any arm had a replicated transition between two distinct
candidate-specific blocks. Correct links produced a two-sided interval in 11/42
cells, versus 6/42 after breaking links, but every shared-transition count was
zero. Most local candidates contain one contiguous variable block, so requiring
two distinct specific blocks is structurally too strict. The 0.5 interval term
then rewards weaker one-block support and lowers exact recovery.

Candidate truncation creates a second hard boundary. Most candidate sequences are
360 bases, while the gapped libraries have fragment mean 420 bases. Among projected
`gapped_narrow` winners, the longest candidate is 370 bases. Even the largest
possible within-candidate fragment therefore has a best-case z-score
`(420 - 370) / 15 = 3.33`, outside the frozen three-sigma compatibility rule.
Narrow-gap recovery cannot be fixed by changing likelihood weights because the
scoring sequence omits the shared flanks on which the mate anchors lie.

## Decision and next design

Retain:

1. quality-aware marginal read-to-candidate placement;
2. candidate-fair fragment/background accounting and multiplicity correction;
3. the 0/54 null calibration and heldout seal.

Replace in a separately frozen version:

1. build a candidate-independent scoring envelope by extending every internal
   candidate with the same observed, depth-leading left and right sphere flanks;
2. make the envelope long enough for the frozen insert distribution, including
   the three-sigma gapped range;
3. split marginal mate alignment from the conditional linkage LLR above;
4. phase one candidate-specific branch block to stable common flank anchors, not
   only one specific block to another;
5. require the conditional linkage term—not total alignment—to improve correct
   over broken links before any heldout qualification.

This experiment supports the core sphere-path idea: explicit placement improves
sequence ranking substantially. It also shows exactly what remains missing—the
candidate path must include the physical fragment's flanking coordinate envelope,
and linkage must be scored against an independent-mate null. V21g and production
remain blocked.

## Artifacts

- preregistration:
  `docs/kmer-sphere-v21f4d-joint-mate-interval-preregistration.md`
- frozen contract:
  `results/kmer_sphere_v21f4d_joint_mate_interval_contract.json`
- development rows:
  `results/kmer_sphere_v21f4d_joint_mate_interval_development.json`
- post-hoc diagnostic:
  `results/kmer_sphere_v21f4d_joint_mate_interval_diagnostic.json`
