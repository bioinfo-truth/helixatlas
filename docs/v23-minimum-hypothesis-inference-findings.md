# V23 最少假设推断引擎 — 首次开发 pass findings

Issue: https://github.com/bioinfo-truth/helixatlas/issues/126
Preregistration: `docs/v23-minimum-hypothesis-inference-preregistration.md`（frozen）
Design: `docs/v23-minimum-hypothesis-inference-design.md`
Runner: `kmer_sphere_v23.py`
Result: `results/kmer_sphere_v23.json`
Status: revealed-development first pass, **not** a qualification. `qualification_claimed: false`.

## What was run

On the V21z.2 six-locus panel, the three-layer minimum-hypothesis engine:

- **placement** — posterior over candidate offsets from per-k-mer discriminative
  anchor (locally-unique k-mers), commit iff Bayes factor `top/second ≥ 20`;
- **flow-copy** — sphere-flow copy number (unambiguous-rounding guard, V22 G5);
- **event-μ** — case-1/case-2/case-3 typing (V22 G2/G3/G6).

## Gate results — all pass

| Gate | Result |
| --- | --- |
| G1 minimum genome | **pass** — `K*=1` for all six loci (repeat redundancy attributed to copy number, 0 coherent residual) |
| G2 placement posterior + τ | **pass** — near/far fragments commit to the correct copy (BF=∞), 0 wrong commits |
| G3 copy number (regression) | **pass** — depth 20 recovers all segments, 0 wrong commits at depth 5/10/20 |
| G4 event classification (regression) | **pass** — 0 major-only sequence events, 24 controlled events case-typed |
| G5 three-layer independence | re-stated (separate code paths, no shared factor) |
| G6 evidence-ownership invariants | re-stated |
| G7 resource envelope | **pass** — per-arm inference 0.017–0.048 s (safety ceiling 1.0 s); indexing 0.42–2.40 s and flow 0.04–0.08 s are separate setup/flow costs |

`passed: true`.

## The two things this pass establishes

### 1. Placement confidence is the posterior — no hand-crafted scoring

`fragment_placement_posterior` derives the placement from the likelihood's own
shape: a locally-unique k-mer (μ=1) is discriminative, a repeated k-mer (μ≥2) is
not. The near fragment (R1 in repeat, R2 in unique flank) commits to copy1 and
the far fragment to copy2 with BF=∞; a repeat-only read abstains. The 11 bp
binary window of V22 is not needed — the posterior reproduces the correct
commit/abstain split, and it does so for *both* the tight (R2 fully in flank)
and the loose (R2 straddling the junction) fragments whenever a unique anchor
exists.

### 2. Bayes-factor and mass-fraction commit rules agree (noiseless regime)

Comparison arm: option 1 (Bayes factor ≥ 20) and option 2 (mass ≥ 0.95) agree on
all 12 commit/abstain decisions (12 agree / 0 disagree). In the exact-Q40
regime the placement posterior is either a δ (unique anchor → BF=∞, mass=1) or
flat (no anchor → BF=1, mass=1/μ), so the two thresholds are equivalent. They
would only diverge under noisy quality, which the frozen panel does not
exercise; that divergence is the honest scope of the comparison and is left to a
future noisy-materialization pass.

## Scope boundaries (not done, not claimed)

- `K=2` is tested only as a unit test on a synthetic committed-wrong segment
  (`tests/test_minimum_genome.py`); the frozen panel has no two-genome control,
  so genome-vs-copy competition on real two-genome material is a future
  qualification step.
- The full factor-graph / message-passing algorithm is not implemented; the
  residual-driven greedy is represented by the minimum-genome attribution
  (`K=1 + copy number`, `K=2` on a committed coherent residual).
- Blind qualification on a fresh panel is not performed.
