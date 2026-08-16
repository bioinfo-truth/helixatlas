# V21f4f preregistration: candidate-relative linkage

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4f_relative_linkage_contract.json`

V21f4e reached 35.6% exact, 16.7% gapped exact and +4.76 points pairing at its
strict 120-base-flank endpoint. Conditional linkage was clearly higher for correct
than broken links, but adding its absolute value did not improve ranking.

V21f4f tests whether linkage must be candidate-relative. For every fragment and
alternate candidate, calculate conditional linkage LLR on the candidate and on
each leave-one-out major-basin path. The relative evidence is candidate LLR minus
the strongest major-basin LLR. Clip it to +/-2; negative evidence always remains,
while positive evidence is admitted only if a frozen number of independent
fragments agree.

## Frozen design

Fix the V21f4e strict model: candidate-independent observed flanks capped at 120
bases per side and reused across arms, marginal mate-alignment weight 2, raw
conditional-linkage weight 0, and the same candidate-fair local/background model.

Run one zero-relative-linkage process control plus the full factorial:

- relative linkage weight: 0.5, 1.0, 2.0;
- minimum positive independent fragments: 0 or 2.

Evaluate log Bayes thresholds 2 and 4 and margins 0 and 1. The source genome is
the independent unit; the six development genomes, 54 positives, 54 no-targets,
technical seed and correct/broken/wrong-orientation arms are unchanged. Candidate
sequences and inferred flanks are generated once from correct reads and fixed
across arms. Heldout remains sealed.

Selection first requires six genomes, at least 18 eligible positives, candidate
fairness and no-target <=2%; then maximize correct exact, pairing gain, gapped
exact, truth-top, and prefer lower weight, replicated-support gating and stricter
thresholds.

## Frozen exit rule

V21f4f passes only if:

1. the zero-relative control reproduces 35.6% exact, 16.7% gapped exact, +4.76
   points pairing and 0/54 no-target;
2. correct exact remains >=35%;
3. correct-minus-broken exact is >=+5 points;
4. gapped exact is >=15% and does not trail broken;
5. no-target false alternates remain <=2%;
6. mean candidate-relative linkage of the winning candidate is at least 0.05
   higher under correct than broken links;
7. no context regresses, wrong orientation does not outperform, candidate fairness,
   determinism and RSS <2 GiB pass.

A pass authorizes robustness/null auditing only, not heldout or production. Frozen
failures are retained without threshold repair.
