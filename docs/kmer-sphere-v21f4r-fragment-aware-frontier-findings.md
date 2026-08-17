# V21f4r findings: fragment-aware frontier and artifact-aware presence

Issue: https://github.com/bioinfo-truth/helixatlas/issues/60

## Decision

V21f4r failed one frozen gate and therefore does not yet authorize a fresh-control
validation.  The 512-state fragment-aware portfolio recovered 3/6 previously
beam-pruned truth paths rather than the required 5/6.  Every other proposal,
presence, component-set, control and process gate passed.

This is a useful near miss rather than a diffuse failure.  The artifact-aware
presence rule eliminated the structural false-positive mechanism exposed by
V21f4q: all 16 new fixed-cycle controls were demoted to
`molecule_or_cycle_ambiguous`, no new no-target or chimera emitted H1, and none of
30 rows with old single-fragment evidence was promoted on that evidence alone.

## Frozen results

| Endpoint | Requirement | Result | Decision |
|---|---:|---:|---|
| Recover six old beam misses | at least 5/6 | 3/6 | **fail** |
| Retain prior truth frontiers | at least 34/36 | 36/36 | pass |
| H0-label truth in component set | 1/1 | 1/1 | pass |
| Single-fragment H1 | 0 | 0/30 | pass |
| Prior multi-fragment H1 retained | at least 11/22 | 22/22 | pass |
| Fresh no-target H1 | 0 | 0/16 | pass |
| Fresh systematic-error H1 | 0 | 0/16 | pass |
| Fresh heterogeneous-chimera H1 | 0 | 0/16 | pass |
| Control false unique | 0 | 0/48 | pass |
| Portfolio / references / RSS | at most 512 / 0 / below 2 GiB | 512 / 0 / 0.325 GiB | pass |

The 91-cell frozen run used 265,600 expanded states and 10.1 seconds total runtime.
Output was deterministic and the V21b heldout remained sealed.

## What worked

### Biological presence is no longer inferred from one molecule

The old block rule found single-fragment evidence in 14/43 positives and all 16
systematic-error controls.  V21f4r promoted none of those rows on single-fragment
evidence:

- 26/43 positives retained artifact-aware H1;
- 14/43 became `molecule_or_cycle_ambiguous`;
- 3/43 remained H0;
- 16/16 systematic controls became ambiguous rather than H1.

All 22 previously correct, multi-fragment retention rows remained H1.  This means
the new rule did not obtain specificity merely by silencing all positives.  It
requires recurrence of the same candidate coordinate on independent fragments,
with at least five cycles of observation-position diversity; single-event paths
also require a third fragment.

The interpretation is now cleaner: one molecule can introduce a plausible path
column, but only cross-molecule, genome-coordinate-consistent evidence establishes
biological presence.

### H0/H1 label symmetry is repaired

The V21f4q label-swap case again selected truth as H0 rather than as a residual
candidate.  The new component set retained it 1/1 and reported two components.
Thus “found first” and “minor strain” are no longer treated as synonyms.  Relative
abundance can be assigned after component discovery.

### The fragment portfolio is non-regressive

Truth remained in the frontier for all 36 prior retention rows.  Fragment-aware
proposal therefore preserved the easy and medium cases while recovering three
hard repeat paths that the frozen 128-state edge beam had lost.

## Why the proposal gate failed

All three remaining misses saturated the 512-state portfolio; recovered cases
peaked below 200 states.  A read-only post-hoc run applied a 768-state cap only to
the three saturated misses and recovered truth in all three.  Their realized peak
state counts were 597, 626 and 757, with only 8--19 completed paths.

This distinguishes active-state pressure from an explosion in final biological
explanations.  The hard repeat traversal temporarily needs more partial sphere
states, but those states collapse to a small completed component set.

The 768 result cannot convert V21f4r into a pass because it was chosen after the
frozen outcome.  It does, however, define a truth-independent next mechanism:
start at 512 states and expand to 768 only when the portfolio actually saturates.
The trigger observes search pressure, not truth, sample label or reference
candidates.  Easy cases retain their smaller realized state set.

## Limitations

- Positive cases are revealed V21f4q development rows, not a new accuracy sample.
- The 48 controls are fresh deterministic draws but reuse the same eight loci and
  artifact families.
- Cycle diversity is a conservative heuristic, not a complete sequencer-error
  model; platform-specific error profiles remain necessary.
- V21f4r establishes two path components but does not estimate their abundance.
- A recurrent biological event and a recurrent identical laboratory chimera can
  remain observationally indistinguishable without UMI or orthogonal evidence.

## Next step

Freeze a V21f4s adaptive-portfolio confirmation before new outcomes:

1. begin with the unchanged 512-state fragment portfolio;
2. expand once to a hard maximum of 768 only on saturation;
3. keep the artifact-aware presence and component-set rules unchanged;
4. use another fresh seed block for no-target, systematic and chimera controls;
5. require 6/6 proposal recovery, 36/36 retention, zero control H1 and bounded
   work before authorizing a genuinely fresh-locus validation.

V21g and V22 remain blocked.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4r-fragment-aware-frontier-preregistration.md`
- implementation: `helixatlas_path/fragment_frontier.py`,
  `helixatlas_path/artifact_presence.py`
- driver: `kmer_sphere_v21f4r_fragment_aware_frontier.py`
- attribution: `kmer_sphere_v21f4r_fragment_aware_frontier_attribution.py`
- frozen contract: `results/kmer_sphere_v21f4r_fragment_aware_frontier_contract.json`
- frozen result: `results/kmer_sphere_v21f4r_fragment_aware_frontier_development.json`
- attribution result: `results/kmer_sphere_v21f4r_fragment_aware_frontier_attribution.json`
