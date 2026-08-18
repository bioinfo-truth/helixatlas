# V21f6b prospective residual-pathlet confirmation findings

Issue: [#94](https://github.com/bioinfo-truth/helixatlas/issues/94)

## Outcome

V21f6b is a **frozen prospective failure**. The implementation, contract, and
thresholds were committed before read generation. Eleven of thirteen checks
passed, but two preregistered checks failed:

1. two positive conditional calls occurred outside the old complete-path
   `presence_observable` label;
2. the fresh panel contained no old-stage `h0_sufficient` cell inside that
   observable subset, so the required H0-rescue mechanism was not exercised.

No parameter or call was changed after seeing these outcomes. V21g remained
sealed.

## Main results

| endpoint | result | gate |
| --- | ---: | --- |
| fresh cells | 64 | fixed design |
| independent genome-locus units | 8 | fixed design |
| presence-observable units | 5 | at least 4 — pass |
| observable-subset unit-macro conditional recovery | 0.50 | at least 0.50 — pass |
| positive conditional calls | 5/16 | descriptive |
| positive languages retaining truth | 5/5 | all — pass |
| no-target/systematic/chimera control plugins | 0/48 | zero — pass |
| unique identities | 0/64 | zero — pass |
| presence-unobservable positive H1 | 2 | zero — **fail** |
| observable old-stage H0 rescued | 0 | at least 1 — **fail** |
| peak RSS | 0.319 GiB | below 2 GiB — pass |

Recovery differed by the sequence-only geometry blocks. Companion loci reached
0.667 unit-macro recovery across three evaluable units; predicted-high loci
reached 0.25 across two evaluable units. The total was exactly the frozen 0.50
threshold, so sensitivity is useful but still limited.

## What the two “unobservable H1” calls mean

Both calls were biologically correct against the simulation truth:

| locus | local pathlet | events | fragments | max 3-cycle fraction | truth compatible |
| --- | ---: | ---: | ---: | ---: | --- |
| `GCF_009494875.1_v21f6b_2` | 43 bp | 16 | 2 | 0.188 | yes |
| `GCF_024330705.1_v21f6b_1` | 25 bp | 5 | 2 | 0.300 | yes |

The discrepancy is caused by the evaluator's estimand. The old
`presence_observable` oracle injects the **complete 160 bp truth candidate** into
the old likelihood model. In these two cells that model found the truth block
eligible but counted only one complete-truth supporting fragment, so it labeled
the cell molecule/cycle ambiguous. V21f6a instead asked whether an exact local
pathlet was reproduced at the same coordinate. It found two independent
fragments.

Thus “complete truth is not observable under the old candidate scorer” and
“a local truth pathlet is observable on the sphere” are not equivalent
statements. This explains the disagreement and supports the new representation,
but it cannot retroactively turn the preregistered safety failure into a pass.
A local-pathlet observability definition must be frozen prospectively in a later
experiment.

## Why the target-mechanism gate was not exercised

Seven positive technical cells were observable under the old oracle. Their old
presence results were six `h1_added` and one `non_identifiable`; none was
`h0_sufficient`. Consequently there was no eligible old H0 miss for V21f6b to
rescue.

This is a design-coverage failure rather than evidence that rescue failed. The
selection was based on genome sequence and geometry, but those properties did
not guarantee that a stochastic 2× alternate read set would land in the narrow
state “old oracle observable yet old caller H0.” Future confirmation should not
select on revealed outcomes, but it can prospectively define the mechanism as
local-pathlet observability rather than demand that a particular older caller
also fail.

## Sensitivity boundary

Four of seven old-oracle-observable positive cells produced no V21f6b plugin.
All four contained raw non-major k-mers, but none contained even one exact
coordinate-consistent k-mer replicated across two fragments. This localizes the
misses to the exact-replication boundary, not state enumeration, ranking, or a
resource limit.

The asymmetry is informative:

- The candidate-injected likelihood oracle can combine imperfect observations
  against a known full truth and is more sensitive.
- Candidate-free discovery refuses to assume that truth and currently requires
  an exact shared 21-mer chain, producing higher precision but lower recall.
- A future improvement should use quality-aware approximate pathlet consensus
  across fragments while preserving the same molecule, coordinate, and raw-cycle
  safeguards. Threshold relaxation on this confirmation set is not authorized.

## Control behavior

All 48 matched controls remained negative. Two controls contained replicated
coordinate k-mers, one systematic-error and one no-target cell. In both cases
the merged chain was driven by fewer than three base events and was rejected.
No chimera emitted a plugin. This prospectively reproduces the important V21f6a
precision result on new genomes and seeds.

## Overall interpretation

V21f6b strengthens three conclusions:

1. Candidate-free local pathlet discovery generalizes with excellent observed
   precision: 5/5 emitted languages retained truth and 0/48 controls activated.
2. The current exact 21-mer replication rule is conservative and misses
   recoverable evidence; it is not yet a production-recall solution.
3. Complete-path observability is no longer an adequate safety oracle for an
   algorithm whose direct output is a local path equivalence class.

The formal experiment still failed, as it should under its frozen gates.

## Recommended next boundary

V21f6c should be a development-only, quality-aware approximate pathlet consensus
prototype. It should begin with the four frozen observable misses, require a
positive signal there without changing V21f6b, and challenge all 48 frozen
controls. The algorithm should align shared sphere pathlets by coordinate,
calculate a base-quality likelihood for a common local sequence, and keep the
existing independent-molecule, paired-geometry, and raw-cycle filters. Once that
mechanism is fixed, a separate new-seed confirmation should use a prospectively
defined local-pathlet observability endpoint. V21g should remain sealed.

Reproduce with:

```bash
uv run python kmer_sphere_v21f6b_residual_pathlet_confirmation.py
uv run python kmer_sphere_v21f6b_residual_pathlet_attribution.py
uv run python -m unittest tests.test_v21f6b_prospective_confirmation
```

Machine-readable files:

- `results/kmer_sphere_v21f6b_residual_pathlet_confirmation_contract.json`
- `results/kmer_sphere_v21f6b_residual_pathlet_confirmation.json`
- `results/kmer_sphere_v21f6b_residual_pathlet_attribution.json`

