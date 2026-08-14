# V21f preregistration: joint major/alternate path likelihood

Issue: https://github.com/bioinfo-truth/helixatlas/issues/23

Contract: `results/kmer_sphere_v21f_joint_likelihood_contract.json`

## Question

Can a caller that separates candidate generation from statistical scoring recover at
least 80% of fully observable local paths while preserving zero/near-zero no-target
reports and a real paired-link advantage?

V21f exposes two APIs: bounded candidate generation, and scoring/call selection.
Scoring compares `major_only_or_error`, `alternate`, and `non_identifiable`
hypotheses.  Alternate joint log odds combine fragment-normalized Phred evidence,
soft paired-fragment compatibility, and repeat copy-number deviance.  Shared trunk
evidence does not count as alternate evidence.

Only V21b development genomes and the frozen V21c–V21e screening slice are used.
The non-regressing soft V21e configuration is the control.  The grid crosses repeat
copy-deviance weight, quality ranking weight, and soft pair-geometry weight while
holding the independently selected quality call thresholds fixed.  All candidates
must exceed joint log odds 2.0.  Selection first requires no-target reports at most
2% and perfect pooled non-repeat recovery, then maximizes complete-observability
exact recovery and repeat recovery.  After selection, the same R1/R2 multisets are
relinked once to measure pairing gain.

## Exit rule

- fully observable exact recovery at least 80% overall;
- substitution and donor-segment exact recovery remain 100%;
- tandem-repeat exact recovery at least 25%;
- no-target false alternate rate at most 2%;
- correct pairing strictly outperforms broken pairing;
- peak RSS below 2 GiB and deterministic candidate/call outputs.

Passing freezes a development candidate for V21g only.  It does not open reserved
heldout genomes, claim end-to-end low-depth sensitivity, promote production software,
or unblock V22.

