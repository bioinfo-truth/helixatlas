# V21f findings: joint major/alternate path likelihood

Issue: https://github.com/bioinfo-truth/helixatlas/issues/23

V21f did not pass its development promotion gate.  The locked grid's best eligible
configuration recovered 42/54 fully observable positives (77.8%), below the
preregistered 80% threshold.  Substitution and donor-segment recovery remained 36/36;
tandem-repeat recovery was 6/18 (33.3%); no-target reporting remained 0/54.  Correct
pairing recovered 42/54 versus 40/54 after mate relinking, a positive 2/54 gain.  Peak
RSS was 0.35 GiB.

The selected configuration retains repeat-copy weight 3.0 and quality ranking weight
0.05, with a softer pair weight 0.05.  Larger repeat-copy penalties consistently
reduced recovery, showing that the current count-deviance approximation is not a
well-calibrated copy-number likelihood under nonuniform read coverage.

## Failure attribution

A posthoc diagnostic generated candidates without applying the call model.  The exact
truth path was present in the candidate set for all 18/18 tandem-repeat cells, while
only 6 were selected.  Truth candidates ranked between first and sixth by the old
depth ordering.  The remaining boundary is therefore candidate ranking/copy-number
likelihood, not missing graph edges or inability to express repeated traversals.

V21f also establishes an explicit software boundary: `generate_candidate_paths`
performs bounded graph traversal, while `score_secondary_candidates` compares
`major_only_or_error`, `alternate`, and `non_identifiable` hypotheses.  The wrapper
is regression-tested to be equivalent to the two-stage API.

The 80% gate is not rounded or repaired after seeing 77.8%.  Reserved-heldout outcomes
remain sealed, V21g / Issue #24 remains blocked, and V22 remains blocked.  A new
preregistered remediation should replace the aggregate repeated-edge count penalty
with a fragment-level ordered traversal likelihood, using the same development panel
but a new version and contract before any heldout reveal.

