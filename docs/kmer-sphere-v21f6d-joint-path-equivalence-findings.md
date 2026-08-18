# V21f6d factorized joint path-equivalence findings

Issue: [#98](https://github.com/bioinfo-truth/helixatlas/issues/98)

## Outcome

V21f6d passed its **revealed development mechanism test**. It converts V21f6c
soft pathlet factors into a bounded factorized evidence-equivalence class without
enumerating a strain catalog, changing `PathLanguage` membership, or making a
presence/unique call.

All four frozen V21f6b misses produced an equivalence containing the simulated
truth and excluding the major path. All 48 matched controls remained
`uninformative`. V21g remained sealed.

## Inference structure

```mermaid
flowchart LR
    L[PathLanguage plugins] --> F[soft factors: null or positioned pathlet]
    F --> C[connect factors whose possible path intervals overlap]
    C --> E[exact bounded solve inside each local component]
    E --> B[retain states within a 2.0 log-weight component band]
    B --> P[factorized path-equivalence]
    P --> X[implicit Cartesian product across disjoint components]
```

The computation depends on the number of interacting local evidence events and
their offset ranges. It does not depend on how many theoretical reference strains
exist. A factor supplies mutually exclusive `{error/null | pathlet alternative}`
states. Factors that can overlap on the sphere are solved jointly; factors in
disjoint path intervals remain independent components.

At every configured bound—component factors, choices, placements, retained
states, hypotheses, or closed-reference members—the solver abstains. It never
keeps the top-ranked subset.

## Development result

| target | states examined | retained factorized states | gain over all-null | truth | major |
| --- | ---: | ---: | ---: | --- | --- |
| `GCF_025151535.1_v21f6b_1`, seed 0501 | 12 | 11 | 223.30 | retained | excluded |
| `GCF_024330845.1_v21f6b_1`, seed 0502 | 827 | 826 | 437.76 | retained | excluded |
| `GCF_025151535.1_v21f6b_2`, seed 0501 | 531 | 530 | 547.18 | retained | excluded |
| `GCF_025151535.1_v21f6b_1`, seed 0502 | 45 | 44 | 210.29 | retained | excluded |

The all-null explanation fell outside the retained band in all four targets.
No target produced an exact sequence or unique identity. The largest joint solve
examined 827 placement states and took 0.314 seconds; peak process RSS during the
complete 52-cell replay was 0.297 GiB.

| matched control | cells | uninformative | hard/unique output |
| --- | ---: | ---: | ---: |
| no-target | 16 | 16 | 0 |
| systematic cycle error | 16 | 16 | 0 |
| chimera | 16 | 16 | 0 |
| **total** | **48** | **48** | **0** |

All source membership/state hashes were unchanged by inference. No resource
bound, rank pruning, molecule reuse, or reference candidate occurred.

## Why the class has zero globally fixed bases

Every target retained truth and excluded major, yet its one-dimensional marginal
projection fixed zero absolute positions. This is not a contradiction.

The evidence says approximately:

> one of these quality-supported local pathlets occurs at one of these
> geometry-compatible offsets.

It does not yet say which single offset is correct. If all correlated offset
states are flattened into independent per-position base sets, every position can
look unresolved even though the **joint pathlet-plus-offset relation** is highly
restrictive. V21f6d therefore preserves the correlated hypotheses and start
ranges as the primary class; `marginal_allowed_bases` is only a lossy diagnostic.

This is an important representation result. Returning to a flat base mask or a
ranked sequence here would destroy information already present in the sphere
coordinates and paired-fragment geometry.

## Evidence-band decision

An initial exact-argmax diagnostic retained three truths but excluded one truth by
about 0.93 log-weight units because the highest-scoring read consensus contained
one low-amplitude read/truth discrepancy. V21f6d therefore uses a fixed 2.0
log-weight band **per independent component** and computes which bases and latent
placements can occur within that band.

This adjustment was made on the revealed development targets. It is not a
preregistered calibration or a posterior credible set. A later prospective test
must freeze the 2.0 band before new reads are generated. Applying the band per
component deliberately preserves factorization; with many components it is more
conservative than one global 2.0 budget.

## Synthetic contracts

Focused tests establish that the solver:

- combines disjoint factor components as an implicit Cartesian product;
- resolves overlapping contradictory factors by retaining the weaker factor's
  null explanation when appropriate;
- preserves tied start offsets as an explicit range;
- respects hard base membership and exact closed-reference scoring;
- rejects molecule reuse across nominally independent factors;
- is factor-order invariant; and
- returns resource-bound abstention rather than rank pruning.

## Interpretation and next boundary

V21f6d demonstrates the inference object we wanted: the output is a correlated
path equivalence, and every evidence plugin acts as another filter or weight on
that object. It is already more informative than the V21f6c operation “score a
supplied truth candidate,” because membership can now be queried for any sequence
without adding that sequence during discovery.

The remaining bottleneck is **coordinate contraction**. A new independent factor
that overlaps part of the current offset range should intersect these correlated
hypotheses and collapse many starts at once. The next development step should
construct controlled multi-component and overlapping-factor examples to measure
that contraction, then freeze a new-seed prospective confirmation. V21f6d does
not yet authorize hardening, presence calling, abundance mixtures, indels, or
V21g.

Reproduce with:

```bash
uv run python kmer_sphere_v21f6d_joint_path_equivalence.py
uv run python -m unittest tests.test_joint_equivalence
```

Machine-readable result:

- `results/kmer_sphere_v21f6d_joint_path_equivalence.json`
