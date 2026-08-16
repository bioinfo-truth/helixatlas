# V21f4e preregistration: common sphere flanks and conditional linkage

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4e_flank_conditional_linkage_contract.json`

V21f4d doubled exact recovery from 9.4% to 21.3%, but broken links reached
23.7%. Its total joint score mixed additive mate alignment with physical linkage.
It also clipped most candidates to 360 bases, making a 420+/-15 bp fragment
incompatible even at the longest narrow-gap winner.

V21f4e tests two frozen remediations: candidate-independent observed sphere flanks
and a conditional linkage likelihood ratio against an independent-mate null.
Heldout remains sealed.

## Frozen algorithm

Using only correct-arm read sequences, build fragment-support counts for oriented
21-mers. Starting from the shared candidate entrance and exit nodes, follow the
highest independent-fragment-support predecessor and successor edge for at most
120 bases per side. Stop at missing or repeated edges. The inferred left and
right strings are fixed once per cell and appended identically to every candidate
in correct, broken-link, and wrong-orientation arms.

For every candidate-independent eligible fragment, separately calculate:

1. marginal quality-aware R1 and R2 alignment evidence;
2. joint ordered-placement evidence under the frozen insert distribution;
3. conditional linkage LLR = joint evidence minus the independent-mate placement
   evidence.

Non-mapping, wrong-order and insert-outlier outcomes remain explicit. Flanks,
candidate generation and eligible fragments never use truth, source labels,
simulated positions, realized inserts or observability.

## Design

The source genome is the independent unit; loci and geometries are nested. Reuse
the V21f4d six-genome development set, 54 positive and 54 no-target cells,
technical seed `2026081505`, and identical candidate sequences across arms.

Run one locked V21f4d process control and a full 2x2 factorial new model:

- common flank length cap: 0 or 120 bases per side;
- conditional linkage weight: 0 or 2;
- marginal mate-alignment weight fixed at 2 for the factorial cells.

The process control retains V21f4d total-joint weight 2 with no new terms. Keep
the V21f4c local model and evaluate log Bayes thresholds 0, 2 and 4, and margins
0 and 1 without refitting.

Selection excludes the process control, first requires six genomes, at least 18
eligible positives, candidate fairness and no-target <=2%, then maximizes correct
exact, correct-minus-broken exact, gapped exact, truth-top rate, and prefers lower
new complexity and stricter thresholds.

## Frozen exit rule

V21f4e passes only if:

1. the process control reproduces V21f4d 21.3% correct exact and 0/54 no-target;
2. all six genomes and at least 18 positives remain eligible;
3. correct exact is at least 25% and improves at least 5 points over V21f4d;
4. correct links exceed broken links by at least 5 points;
5. gapped exact is at least 10% and does not trail broken links;
6. no-target false alternates remain <=2%;
7. correct-minus-broken mean conditional linkage LLR is at least +0.05;
8. no context regresses, wrong orientation does not outperform, candidate-fragment
   fairness and determinism pass, and peak RSS is below 2 GiB.

A pass authorizes a separate robustness audit, not heldout or production. Any
failure is retained without changing weights, thresholds or flank length.
