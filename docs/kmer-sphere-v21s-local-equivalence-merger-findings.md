# V21s local equivalence merger oracle findings

Issue: [#119](https://github.com/bioinfo-truth/helixatlas/issues/119)

## Decision

V21s passes its architecture contract.  The exact local oracle is retained as
the correctness baseline for a threshold-free merger.  It does not replace the
production caller and it does not claim biological recovery or qualification.

The decisive boundary is upstream: a downstream merger cannot recover a path
hypothesis that E0 never constructed.  The next implementation step is therefore
a raw-read soft-factor adapter that emits singleton and ambiguous observations
without a replicated-edge admission gate.

## What was implemented

`local_equivalence_merger.py` represents:

- local sphere intervals by future-relevant boundary signatures;
- alternative local walks without a global strain catalog;
- inconsistency causes as latent local variables;
- paired-link evidence as a sparse relation between local components;
- residual-driven structural refinement as a distinct operation;
- evidence provenance by physical molecule and observation channel;
- explicit logical conflicts as the only candidate-elimination mechanism.

The oracle exactly enumerates only one evidence-connected local factor group at
a time.  Disconnected groups remain separate and no global Cartesian product is
materialized.  This reference implementation intentionally has no biological
threshold, rank pruning or resource cap.

## Synthetic correctness result

All eight deterministic software checks pass:

1. one read retains an alternate path with nonzero weight;
2. overlapping `A -> B` and `B -> C` intervals form one local component;
3. repeat coordinates remain simultaneous weighted alternatives;
4. paired-link is neutral without an informative relation and reweights only
   the linked local components when present;
5. independent quality evidence moves an event continuously from an error-led
   explanation toward a minor-strain-led explanation;
6. unexplained residual evidence can add a local branch instead of being
   discarded;
7. every permutation of the same opinions gives the same complete state hash;
8. one physical observation channel cannot be counted twice, while a distinct
   conditional pair-geometry channel from the same molecule remains valid.

The new tests also pass alongside the retained V21h/V21i joint-equivalence and
sphere-automaton tests.

## Revealed-artifact shadow result

The frozen shadow audit reads the existing V21q and V21r result artifacts.  It
contains 47 category-row evaluations; these are not 47 independent samples and
some rows participate in more than one category.

| Shadow category | Evaluations | New local semantics |
|---|---:|---|
| compatible factor with fewer than two pair opinions | 3 | paired is neutral; local factor retained |
| extraction abstention | 2 | extraction is unresolved; local factor retained |
| compound passthrough | 42 rows / 54 factors | all causes remain unresolved; no automatic biological label |

All 47 shadow evaluations retained the input local factor.  Every merger audit
reported zero biological hard thresholds, no rank pruning and no global
Cartesian product.

This is a semantics result, not an accuracy result.  The derived V21q artifact
does not contain enough path detail to re-run candidate discovery or estimate
whether a retained factor is biologically correct.

## Upstream information-loss audit

V21r contains 273 E0-negative rows:

| Existing absence reason | Rows |
|---|---:|
| no replicated specific factor | 249 |
| missing path-start anchor | 12 |
| incomplete truth-edge observation | 11 |
| resolution-language mismatch | 1 |

These rows are explicitly reported as `upstream_information_loss_not_recoverable_from_derived_artifact`.
V21s does not claim to recover them.  In particular, 249 rows lost the local
hypothesis at the replicated-specific-edge gate before a merger could assign it
any weight.

## Interpretation

The positive result is architectural:

- absence of paired evidence no longer acts as evidence against a path;
- an extraction failure remains local rather than vetoing the complete arm;
- compound inconsistency is represented as unresolved competition rather than
  automatically passing as biological;
- local state learning and path refinement coexist in one auditable factor
  graph;
- unrelated genome regions do not interact computationally.

The result does not yet show that raw reads generate the correct local
alternative, nor that quality-derived weights are calibrated.  Those questions
belong to the adapter and real evidence replay, respectively.

## Next boundary

The smallest justified follow-up is a raw-read soft-factor adapter in shadow
mode.  It should convert every observed ordered k-mer walk, including singleton
and multi-coordinate observations, into provenance-bearing local opinions.  It
must not use the truth path, a reference candidate list, or a replicated-read
admission threshold.  Its first success criterion is truth-path retention on a
small set of V21r failures; probability calibration and production presence
calling remain later steps.

Machine-readable artifacts:

- [`results/kmer_sphere_v21s_local_equivalence_merger_contract.json`](../results/kmer_sphere_v21s_local_equivalence_merger_contract.json)
- [`results/kmer_sphere_v21s_local_equivalence_merger.json`](../results/kmer_sphere_v21s_local_equivalence_merger.json)
