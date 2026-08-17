# V21f4h preregistration: observed directed-edge equivalence audit

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4h_edge_equivalence_audit_contract.json`

V21f4g found connected multi-fragment truth chains in 2/3 frozen cases but did
not improve candidate identity. Each truth exposed only one block relative to the
major path. V21f4h keeps exactly those three positive cases and matched no-target
controls and asks whether the truth and its strongest V21f4g competitor differ on
edges that the reads actually observe.

This is a post-hoc mechanistic audit of fixed prior outcomes, not a new caller or
a performance estimate. No new development cell and no heldout genome is opened.

## Frozen comparisons

For each positive correct arm, fix the competitor to the V21f4g winner when the
truth did not rank first; when truth ranked first, fix the runner-up. Store sequence
hashes in the contract. The same truth/competitor pair is evaluated under correct
and broken mate links. For each matched no-target with at least two V21f4g rows,
compare its already fixed top two candidates; structurally empty controls remain
explicitly non-evaluable.

Use the same candidate-independent 120-base flanks, FR orientation and empirical
insert distribution as V21f4g. There is no parameter grid.

## Observed edge signature

A 21-mer is one directed edge between two 20-mer sphere nodes. A 22-mer is one
observed transition between adjacent directed edges. For each truth/competitor
pair, form candidate-exclusive 21- and 22-mer sets and intersect them with exact,
forward-oriented R1 and R2 observations. Aggregate each token by independent
paired fragment; duplicates within a fragment count once.

Report for both candidates:

- number of exclusive tokens observed at least once and by at least two fragments;
- number of independent fragments carrying exclusive evidence;
- two-sided fragments carrying exclusive evidence in both mates;
- `sum(log1p(fragment support))`, with 21-mer weight 1 and 22-mer weight 0.5;
- compatible paired placements, candidate-only compatible fragments and mean
  conditional linkage.

First-candidate preference is lexicographic: weighted exclusive-edge mass,
candidate-only compatible fragment count, then mean conditional linkage. Correct
versus broken direction compares the corresponding three signed deltas in the
same order. This is diagnostic only.

## Frozen decision rule

A competitor-relative edge ranker is authorized only if every condition holds:

1. truth and competitor are edge-separable in at least 2/3 correct-arm cases;
2. observed evidence favors truth in at least 2/3 correct-arm cases;
3. truth-exclusive evidence occurs in at least two independent fragments in at
   least 2/3 cases;
4. the correct association has a stronger truth-versus-competitor preference tuple
   than broken association in at least 1/3 cases;
5. no evaluable matched no-target comparison has a replicated two-fragment
   exclusive-edge signal on either candidate;
6. candidate-fragment accounting, deterministic replay, RSS below 2 GiB and the
   heldout seal pass.

If the audit fails, do not implement or tune an edge ranker. Classify each failed
case as observational equivalence, competitor-favored observed error/major signal,
or pair-association failure, then stop. A pass authorizes implementation only on
these same cases under a separately frozen contract.
