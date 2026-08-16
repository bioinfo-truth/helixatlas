# V21f4f findings: candidate-relative linkage

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4f **fails its frozen development exit rule**. Candidate-relative linkage
preserves the V21f4e strict endpoint—35.6% correct exact, 16.7% gapped exact and
0/54 no-target reports—but it does not change an exact call. Correct-minus-broken
exact remains +4.76 points, just below the frozen +5-point gate, and the mean
relative-linkage separation is only +0.0021 versus the required +0.05. Heldout
remained sealed.

## Frozen result

The selected endpoint was `r0.5_s2_l4.0_m0.0`: relative-linkage weight 0.5,
at least two independently positive fragments, log Bayes threshold 4 and margin
zero. Candidate sequences, 120-base observed flanks and fragment sets were fixed
across correct, broken and wrong-orientation arms.

| Endpoint | Result | Gate | Pass |
|---|---:|---:|:---:|
| V21f4e strict control | 35.6% exact, 16.7% gapped, 0/54 null | reproduce | yes |
| Correct exact | **35.6%** | >=35% | yes |
| Broken exact | 30.8% | descriptive | — |
| Pairing gain | **+4.76 pp** | >=+5 pp | **no** |
| Gapped correct / broken exact | **16.7% / 16.7%** | correct >=15%, delta >=0 | yes |
| Winning-candidate relative-linkage gain | **+0.0021** | >=+0.05 | **no** |
| No-target false alternate | **0/54** | <=2% | yes |
| Wrong-orientation exact | 17.1% | <=correct | yes |
| Candidate fairness / deterministic | yes / yes | required | yes |
| Peak RSS | 0.358 GiB | <2 GiB | yes |

The full weight/support grid produced the same selected-threshold exact rates.
At weight 0.5 only one of 42 correct-arm winners changed, from one wrong candidate
to another wrong candidate; no broken-arm winner changed. No report/no-report
decision changed at the selected threshold.

## What the experiment did reveal

Replicated relative support distinguishes physical pair association even though
it does not identify the sequence winner. The selected winning candidate had at
least two positive fragments in 27/42 correct-link cells versus 19/42 broken-link
cells (genome-macro rates 63.4% versus 44.5%). In paired cell comparisons, correct
links had more positive fragments than broken links in 22 cells, tied in 11, and
had fewer in 9. This is a real association-level signal.

It is not a candidate-identity signal. Exact winners and non-exact winners both
span the full support range. Applying the replicated-support condition as a hard
reporting gate would discard true exact calls as well as broken-link calls: at a
post-hoc count level, correct exact falls from 15/42 to 10/42 while broken exact
falls from 13/42 to 7/42. This diagnostic was not used for selection.

The candidate-relative mean is negative in both arms (-0.0024 correct, -0.0045
broken). The per-fragment strongest-major null is too adaptable: a different
major-basin path can explain each fragment, so the subtraction removes most of
the useful evidence. Increasing the frozen weight to 2 changed only one correct
and one broken winner and did not improve exact recovery. More weight or a
post-hoc threshold is therefore not the next remedy.

## Decision and next experiment

Retain common observed flanks, marginal mate alignment, candidate fairness, null
calibration and the replicated-linkage count as an association diagnostic. Reject
candidate-relative linkage as an additive candidate-ranking term.

The next development experiment should infer **one shared alternate sphere path
across multiple paired fragments**, rather than let every fragment choose its own
major-path null. A bounded branch-local decoder should alternate between
fragment assignment (major, alternate or background) and one connected directed
path constrained by mate order and insert-length intervals. Candidate sequences
are evaluated only after that shared path is inferred. Its decisive tests are
truth-path rank, correct-versus-broken separation, gapped recovery, null safety
and whether the inferred path is supported by multiple independent fragments.
V21g and production remain blocked until that shared-path test passes.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4f-relative-linkage-preregistration.md`
- contract: `results/kmer_sphere_v21f4f_relative_linkage_contract.json`
- development rows: `results/kmer_sphere_v21f4f_relative_linkage_development.json`
