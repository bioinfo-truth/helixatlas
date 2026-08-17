# V21f4p preregistration: block-aware denoised path classes

Issue: https://github.com/bioinfo-truth/helixatlas/issues/56

## Question and fixed boundary

Can the frozen V21f4o fragment-block evidence repair denoised class ranking and
representative selection without changing H0/H1 presence?

This is a targeted development remediation. The identity set comprises the 38
V21f4o development cells with frozen H1: nine rescued cells and 29 retained old
H1 cells. The tenth rescue target has no sphere frontier and remains outside
identity inference. All 32 development no-target cells are replayed only to prove
that presence remains unchanged. Previously examined internal-validation outcomes
are diagnostic only, and V21b reserved-heldout remains sealed.

Source genome by locus remains the independent biological unit. Conditions and
seeds nested within a locus are technical observations, not independent genomes.

## Frozen mechanism pilot

Four V21f4o rescue cells are selected before V21f4p outcomes:

1. `GCF_009493705.1_v21f4n_1`, copies 5, interrupted, 0.5x, insert 420,
   constant quality, seed 2026081805;
2. `GCF_009493705.1_v21f4n_2`, copies 3, perfect, 2x, insert 420,
   cycle quality, seed 2026081806;
3. `GCF_019249765.2_v21f4n_1`, copies 8, perfect, 2x, insert 220,
   cycle quality, seed 2026081806;
4. `GCF_019249765.2_v21f4n_2`, copies 5, perfect, 2x, insert 420,
   constant quality, seed 2026081806.

The first three have block-rank-one truth but old denoised truth-class rank two.
The fourth is the hard near-tie in which truth has block rank two. Pilot success
requires truth in the new top evidence set in 4/4 cells and exact truth as the
reported representative in at least 3/4.

## Frozen inference

- V21f4o presence, molecule lower-bound handling, sphere frontier, block scores,
  and all thresholds remain unchanged.
- V21f4n event denoising still defines the initial equivalence classes. No class
  member is invented or removed.
- Map each raw frontier member to its V21f4o molecule-lower-bound block net gain.
  A class score is the maximum member score, not a sum over raw paths. This makes
  the result invariant to how many near-duplicate paths the beam happens to emit.
- The class representative is the actual member sequence with maximum block net
  gain. Deterministic ties use sequence hash order.
- Rank classes by their maximum member evidence. Every class within
  `log(20)` of the leading class belongs to one top evidence-equivalence set. This
  is a 20:1 likelihood-support boundary, not a calibrated posterior probability.
- If the top set contains more than one denoised class or more than one member
  sequence, status is `multi_explanation`; otherwise it is `resolved`.
- No reference sequence, truth label, source label, permutation null, fragment
  start, or realized insert is accepted by the class-ranking API.

## Process controls

Deterministic controls require:

- a high-block-evidence member overrides an old posterior-mass-leading class;
- two classes within `log(20)` remain one top multi-explanation set;
- a class outside `log(20)` is excluded from the top set;
- duplicating weak raw members does not change class score or representative;
- a representative is always an observed frontier member.

## Frozen gates

Mechanism pilot:

- top evidence-set truth coverage 4/4;
- exact representative recovery at least 3/4;
- all process controls pass, deterministic, zero reference candidates, RSS <2 GiB.

Development expansion:

- top evidence-set truth coverage 9/9 rescued cells;
- top evidence-set truth coverage 29/29 retained cells;
- exact representative recovery at least 7/9 rescued cells;
- exact representative recovery at least 25/29 retained cells;
- V21f4o presence remains 9/10 rescues and 29/29 retained cells;
- no-target H1 remains 0/32;
- all process and resource controls continue to pass.

## Stopping rule

Pilot failure stops expansion. Development failure freezes the boundary and does
not authorize fresh validation. A full pass authorizes only a separately frozen
fresh-locus validation; it does not turn these reused development cells into an
independent benchmark or authorize V21g.
