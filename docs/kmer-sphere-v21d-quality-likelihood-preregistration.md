# V21d preregistration: quality-aware error likelihood

Issue: https://github.com/bioinfo-truth/helixatlas/issues/21

Contract: `results/kmer_sphere_v21d_quality_likelihood_contract.json`

## Question

Can base qualities and independent-fragment aggregation distinguish a coherent
minor path from sequencing-error detours, reducing the very high V21c no-target
report rate without losing fully observable true paths?

Only the V21b development genomes and the V21c screening slice are authorized.
Reserved-heldout genomes remain unopened.  The locked V21c repeat state is the
control.  Quality candidates cross minimum independent fragments, quality score
weight, and minimum multiple-testing-adjusted log odds.  Selection first minimizes
no-target reports, then maximizes complete-observability exact recovery and repeat
recovery, with deterministic parameter strictness as the final tie-break.

For each observed k-mer, Phred values yield the probability that the whole k-mer is
correct.  Candidate-specific support is aggregated within fragment and divided by
k so one erroneous base, which creates up to k erroneous edges, is not counted k
times.  Fragments are independent evidence units.  Candidate evidence pays a
logarithmic search-space penalty based on observed graph edges.  Missing or invalid
quality falls back conservatively to Q20.

## Exit rule

The selected development configuration must reduce no-target false alternates to at
most 2%, must not reduce exact recovery among fully observable positives relative to
V21c, must not reduce repeat exact recovery, and must stay below 2 GiB peak RSS.
Passing licenses the quality model for paired-geometry development only; it does not
open heldout, promote a caller, or unblock V22.

