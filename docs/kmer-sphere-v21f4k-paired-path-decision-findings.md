# V21f4k findings: sphere paired-path decision

## Outcome

V21f4k cleanly separates edge-path discovery from paired-end evidence.  Correct
and broken arms use exactly the same unlinked mate multiset and consequently
propose identical major paths, identical residual paths, and identical edge-only
gains in all three blocks.  The candidate-free proposal equals the exact alternate
path in all three positives.

After correcting a documented R2-orientation bug in the v1 flank implementation,
joint mate placement favors correct links in substitution and tandem-repeat blocks,
but not in the donor / gapped-wide block.  The frozen v2 contract therefore
**does not pass**: correct pair-linkage gain exceeds broken in 2/3 rather than the
required 3/3, and correct has more compatible fragments in 1/3 rather than 2/3.

This is a positive mechanism result with a real small-sample resolution boundary,
not authorization for broader validation.

## Pairing-invariant proposal

| Mechanism | Edge-only net gain | Correct/broken proposal equal? | Exact alternate path? |
|---|---:|---|---|
| substitution / abutting | 30.530 | yes | yes |
| tandem repeat / gapped narrow | 9.294 | yes | yes |
| donor segment / gapped wide | 18.134 | yes | yes |

The changed donor edge gain relative to V21f4j comes from treating each mate as an
independent proposal observation instead of deduplicating both mates under a pair
ID.  It is nevertheless exactly invariant across correct and broken arms.  No
reference strain candidates are used.

## Joint pair decision

| Mechanism | Correct linkage gain | Broken linkage gain | Correct compatible | Broken compatible | Correct H1? |
|---|---:|---:|---:|---:|---|
| substitution | 4.734 | -1.401 | 6 | 4 | yes |
| tandem repeat | -1.053 | -1.177 | 1 | 1 | no |
| donor segment | 3.187 | 4.536 | 4 | 5 | yes |

All three paths remain exact.  Pair conditioning retains H1 in 2/3 positives and
calls H1 in 0/3 matched no-targets.  As in V21f4j, two no-targets are structural
abstentions rather than H0-identifiable negatives.

Frozen v2 gate summary:

| Gate | Observed | Required | Result |
|---|---:|---:|---|
| Pairing-invariant proposals | 3/3 | 3/3 | pass |
| Positive distinct / exact proposals | 3/3 / 3/3 | 3/3 / >=2/3 | pass |
| Correct pair-conditioned H1 | 2/3 | >=2/3 | pass |
| Correct linkage gain > broken | 2/3 | 3/3 | **fail** |
| Correct compatible fragments > broken | 1/3 | >=2/3 | **fail** |
| Correct no-target H1 | 0/3 | 0/3 | pass |
| Max graph states / candidates / RSS | 35,933 / 0 / 0.352 GiB | <=250,000 / 0 / <=2 GiB | pass |

## V1 implementation failure and v2 correction

V1 produced zero inferred right-flank bases in every block, versus 90--113 left
bases.  The unlinked-mate transformation had discarded mate role without converting
stored R2 from FASTQ reverse-complement orientation back to the fragment's forward
orientation.  Candidate-free graph discovery includes both orientations and was
unaffected, but directional flank walking could not see downstream R2 evidence.

V2 was frozen before rerunning and changed only this orientation normalization.
Parameters, gates, data, and seeds were unchanged.  Right flanks became 102, 117,
and 105 bases.  Linkage separation improved from 1/3 to 2/3.  Both v1 contract and
result remain archived.

## Why donor / gapped-wide remains reversed

The donor block has only four informative correct fragments and a broad 420 +/- 60
bp insert distribution.  Best placement z-scores were:

- correct: 0.75, 1.45, 1.50, 1.55;
- broken: 0.18, 0.73, 0.78, 0.80, 1.53.

The fixed broken rotation happened to construct five geometrically plausible
pairs, four closer to the library mean than most correct fragments.  This is not
recoverable by replacing the bounded geometry score with an exact Gaussian score;
the latter would favor the broken arm even more.  Given only these reads and the
frozen insert distribution, the broken linkage is genuinely plausible.

This clarifies the theoretical claim.  A pair restricts the set of sphere walks,
and multiple pairs multiply those constraints, but the evidence is probabilistic.
A wide corridor plus few informative fragments can admit chance pairings.  Correct
links are not guaranteed to beat every single permutation.

## Next experiment

The appropriate null is now a conditional permutation distribution rather than one
arbitrary half-rotation.  For every H0-identifiable block:

1. freeze the unlinked sphere proposal once;
2. keep all read sequences fixed;
3. generate many deterministic R2 permutations, excluding the identity;
4. compute joint-placement linkage for each permutation;
5. report the correct link's empirical percentile and calibrated tail probability;
6. block inference by source genome and require replication across mechanisms and
   insert-width strata.

This tests whether correct pairing is unusually coherent relative to all plausible
link assignments, while preserving the candidate-free path proposal and avoiding
threshold tuning against one lucky or unlucky broken control.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4k-paired-path-decision-preregistration.md`
- v2 amendment: `docs/kmer-sphere-v21f4k-paired-path-decision-amendment-v2.md`
- implementation: `helixatlas_path/paired_residual.py`
- v1 contract/result: `results/kmer_sphere_v21f4k_paired_path_decision_contract_v1.json`, `results/kmer_sphere_v21f4k_paired_path_decision_v1.json`
- v2 contract/result: `results/kmer_sphere_v21f4k_paired_path_decision_contract_v2.json`, `results/kmer_sphere_v21f4k_paired_path_decision_v2.json`
