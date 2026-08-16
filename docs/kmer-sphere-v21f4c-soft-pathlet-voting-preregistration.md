# V21f4c preregistration: soft sphere prior and ordered pathlet voting

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4c_soft_pathlet_voting_contract.json`

V21f4b eliminated long-path no-target calls but recovered only 9.4% exact paths.
Its post-hoc audit found that hard factor assignment excluded 10/42 truths before
alternate comparison and that whole-fragment cosine ranked only 6/28 retained
truths first. V21f4c tests the predeclared remediation: factors become soft
priors, while ordered candidate-specific pathlets and repeated fragment support
become the primary additional evidence.

This is development-only. It retains the V21f4b candidate-fair mixture,
background/error state, multiplicity correction, candidate generator, eligibility,
and heldout seal.

## Frozen changes

All non-dominant generated paths enter alternate comparison regardless of factor
assignment. Sphere factor similarity contributes only a bounded additive prior.
When a tested candidate belongs to the major basin, it is removed from that
candidate's H0 basin (leave-one-out); the depth-leading path remains the major
safety anchor.

For each candidate relative to its leave-one-out major basin:

1. identify candidate pathlets absent from every major-basin path;
2. compute each fragment's longest ordered run of those specific pathlets;
3. add a per-fragment `log1p(run)` term;
4. find the longest candidate run supported by at least two independent
   fragments;
5. add a diminishing shared-transition bonus proportional to
   `log1p(shared_run) * log1p(supporting_fragments)`.

Duplicate observations remain deduplicated by the embedding. Every candidate
must retain the same fragment-set digest and contribution count. No source label,
truth, candidate rank, fragment start, or realized insert enters projection or
factor fitting.

## Units and controls

The source genome is the independent unit. Reuse the same 54 positive and 54
no-target long-path development cells, technical seed `2026081505`, six genomes,
three contexts, and three geometries as V21f4b. Generate candidates once from
correct links and reuse them for correct, broken-link, and wrong-orientation arms.

Positive eligibility is unchanged: truth among at least two generated paths and
no complete truth contained in one mate. All no-target cells enter specificity.

## Frozen screen

Lock the V21f4b selected base likelihood: sequence scale 8, geometry weight 0.25,
missing-geometry penalty 0.5, background fraction 0.10, branch radius 20, graph
weight 1.0, maximum three major-basin paths, and the same abundance grid.

Screen the full factorial:

- soft factor-prior weight: 0, 1;
- ordered specific-run weight: 0.5, 1.0;
- shared-transition vote weight: 0.25, 0.5.

Evaluate each core result without refitting at adjusted log Bayes thresholds 0,
2, and 4 and top-runner margins 0 and 1.

Selection first requires all six genomes, at least 18 eligible positives,
candidate-fragment fairness, and no-target false alternate rate at most 2%. Then
maximize correct-link genome-macro exact recovery, correct-minus-broken exact,
gapped exact, truth-top rate, and prefer lower evidence weights and stricter
operating thresholds.

## Frozen exit rule

V21f4c passes only if:

1. all six genomes and at least 18 positives are eligible;
2. correct-link genome-macro exact recovery is at least 25%;
3. correct links exceed broken links by at least 5 points;
4. no-target false alternate rate remains at most 2%;
5. gapped correct-link exact is at least 10% and not below broken;
6. no context has lower correct-link than broken-link exact;
7. exact recovery improves at least 10 points over V21f4b 9.4%;
8. truth-top rate improves at least 10 points over V21f4b 13.7%;
9. wrong orientation does not outperform correct links;
10. every candidate uses the identical fragment digest/count, output is
    deterministic, all tests pass, and peak RSS is below 2 GiB.

A pass authorizes a separate robustness/null audit, not heldout or production.
Any failure is retained without modifying weights or thresholds.

