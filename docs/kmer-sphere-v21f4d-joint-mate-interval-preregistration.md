# V21f4d preregistration: joint mate-to-path interval likelihood

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4d_joint_mate_interval_contract.json`

V21f4c admitted 35/42 truth candidates to alternate ranking and retained zero
long-path no-target calls, but recovered only 9.4% exact paths. Its diagnostic
showed that replicated local pathlet runs occur in 28/35 truths and 30/35 winning
candidates. Local walk coherence is therefore not sufficient to establish that
two separated read anchors belong to one strain path.

V21f4d tests the predeclared remediation: explicitly place both mates on every
candidate, marginalize over legal joint placements with sequence quality, FR
order and fragment-length likelihood, then vote for candidate-specific directed
branch blocks connected by one physical fragment.

This is development-only. Candidate generation, the candidate-fair
major/alternate/background mixture, multiplicity correction, V21f4c local-run
terms, eligibility, and the reserved-heldout seal remain unchanged.

## Frozen algorithm

For each candidate and candidate-independent eligible fragment:

1. enumerate at most 16 R1 and forward-R2 placements supported by at least three
   exact 21-mer seeds per mate;
2. score each mate placement by mean quality-aware base log odds versus a random
   base model;
3. enumerate ordered placement pairs and score their implied physical fragment
   length under the cell's frozen insert mean and standard deviation;
4. log-average compatible placement-pair scores and apply a fixed 0.25
   ambiguity penalty; non-mapping, wrong-order and insert-outlier outcomes remain
   explicit for every fragment;
5. relative to the leave-one-out major basin, group consecutive candidate-specific
   21-mers into directed branch blocks;
6. add per-fragment evidence when a legal joint placement observes specific
   blocks, with stronger evidence when R1 and R2 anchor ordered distinct blocks;
7. add diminishing shared-block and shared-transition support only when at least
   two deduplicated fragments agree.

No source label, truth, candidate rank, simulated fragment start, realized insert,
observability, or heldout outcome enters the caller.

## Units and controls

The independent unit is the source genome; loci and geometries are nested. Reuse
the same six development genomes, 54 positive and 54 no-target cells, technical
seed `2026081505`, three contexts, and three geometries as V21f4c. Generate
candidates once from correct links and reuse the exact same candidate sequences
for correct, broken-link, and wrong-orientation arms.

Eligibility remains truth among at least two generated paths with no complete
truth contained in one mate. This label is evaluation-only. Every no-target cell
enters specificity.

## Frozen two-factor screen

Lock the V21f4c local model: sequence scale 8, geometry weight 0.25,
missing-geometry penalty 0.5, factor prior 0, ordered specific-run weight 1,
shared-transition weight 0.25, background fraction 0.10, branch radius 20, and
graph weight 1.

Run the full two-level factorial:

- joint placement likelihood weight: 0 and 2;
- joint interval/block vote weight: 0 and 0.5.

The `0/0` cell is the locked V21f4c process control. Evaluate adjusted log Bayes
thresholds 0, 2 and 4, and runner-up margins 0 and 1 without refitting.

Selection first requires all six genomes, at least 18 eligible positives,
candidate-fragment fairness, and no-target false alternate rate at most 2%. It
then maximizes correct-link genome-macro exact, correct-minus-broken exact,
gapped exact, truth-top rate, and prefers lower new weights and stricter operating
thresholds.

## Frozen exit rule

V21f4d passes only if:

1. the `0/0` control reproduces V21f4c 9.4% exact and 0% no-target;
2. all six genomes and at least 18 positives remain eligible;
3. correct-link exact is at least 20% and improves at least 7.5 points over V21f4c;
4. correct links exceed broken links by at least 5 points;
5. truth-top rate improves at least 7.5 points over V21f4c 9.4%;
6. gapped correct-link exact is at least 10% and not below broken;
7. no-target false alternates remain at most 2%;
8. the selected winner's compatible-joint-placement rate is at least 5 points
   higher with correct than broken links;
9. no context regresses, wrong orientation does not outperform correct links,
   every candidate uses the identical fragment digest/count, output is
   deterministic, all tests pass, and peak RSS is below 2 GiB.

A pass authorizes a separate robustness/null audit, not heldout or production.
Any failure is retained without changing this screen or its thresholds.
