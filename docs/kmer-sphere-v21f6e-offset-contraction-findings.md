# V21f6e independent-overlap offset-contraction findings

Issue: [#100](https://github.com/bioinfo-truth/helixatlas/issues/100)

## Outcome

V21f6e passed all 13 checks in its **revealed synthetic mechanism test**.
Independent pathlet factors contracted each other's offset equivalence sets when
their sphere paths overlapped and contained enough non-repeating information.
The computation used no reference candidates and no rank pruning.

The strongest example began with five allowed starts for each of two factors:
25 standalone offset combinations. Joint overlap compatibility retained exactly
one combination while preserving the truth. Periodic paths deliberately retained
multiple indistinguishable offsets, disjoint paths remained factorized, and
incompatible evidence retained alternative null explanations instead of forcing
a false fused path.

## Mechanism

```mermaid
flowchart LR
    A[Pathlet A: 5 starts] --> J[exact overlap compatibility]
    B[Pathlet B: 5 starts] --> J
    J --> N[aperiodic overlap: 1 state]
    J --> R[period-4 overlap: 7 states]
    J --> T[period-1 overlap: 25 states]
    A --> D[disjoint intervals]
    B --> D
    D --> C[implicit Cartesian product: 25 states]
```

Each factor is a source-independent statement of the form “this pathlet, or its
null/error explanation, occurs within this offset interval.” The solver joins
only factors whose possible intervals overlap. A start pair survives exactly
when the bases implied on their shared sphere path are compatible within the
fixed evidence band. It therefore works on local anomalous evidence events, not
on a theoretical list of strains.

## Controlled results

| case | standalone states | joint states | ratio | interpretation |
| --- | ---: | ---: | ---: | --- |
| aperiodic overlap | 25 | 1 | 0.04 | unique relative placement |
| period-4 overlap | 25 | 7 | 0.28 | partial contraction; repeat phase remains |
| period-1 overlap | 25 | 25 | 1.00 | no offset information exists |
| aperiodic disjoint | 25 | 25 | 1.00 | independent components stay factorized |
| incompatible donor | 1 | 2 | 2.00 | two null-backed explanations, no false fusion |

All five cases retained the truth, preserved source-language membership and
state hashes, and were invariant to factor order. None emitted an exact sequence
or unique identity. The conflicting donor case accepted both the truth-backed
and donor-backed explanation and identified both factor null modes, which is the
correct unresolved result under contradictory evidence.

An exhaustive eight-base contract compared all 65,536 DNA sequences against
direct likelihood evaluation. The equivalence-class membership implementation
had zero disagreements and accepted exactly one sequence.

## Interpretation

This supplies the missing positive mechanism behind V21f6d's correlated output.
One pathlet can have a wide absolute offset range, yet two overlapping pathlets
can determine their relative placement and collapse most or all combinations.
Multiple paired-read-derived factors can therefore narrow a path equivalence
without choosing a ranked strain candidate.

The amount of contraction follows sequence information content:

- non-repeating shared paths strongly constrain relative offsets;
- tandem repeats preserve the offset phases that the data cannot distinguish;
- non-overlapping paths provide no relation and must remain an implicit Cartesian
  product; and
- inconsistent factors widen into explicit error/null alternatives rather than
  inventing a consensus.

This also shows why fixed-base count is not a sufficient summary. The period-1
case fixed 22 bases because every pathlet contains `A`, but retained all 25
offset combinations. Conversely, a class can contain strong correlated path
information even when a flattened marginal has few fixed absolute positions.
The primary object must remain the joint pathlet-plus-offset equivalence class.

## Boundary and next step

V21f6e is a synthetic mechanism result, not a biological performance estimate.
The test supplied two source-disjoint factors directly; it did not discover a
valid partition of real sample reads into independent factors. Cases were
equal-length substitutions, and the experiment did not test presence calling,
abundance, indels, or production resource scaling. V21g remains sealed.

The next bottleneck is therefore upstream evidence organization: construct a
candidate-free plugin that proposes source-disjoint overlapping factor covers
from actual paired reads, forbids molecule reuse, and preserves alternative
covers as an equivalence rather than ranking one. It should first be exercised
on a few materialized paired-read positives and matched controls. Only after a
clear positive signal should it be expanded into a frozen prospective panel.

Reproduce with:

```bash
uv run python kmer_sphere_v21f6e_offset_contraction.py
uv run python -m unittest tests.test_offset_contraction \
  tests.test_v21f6e_offset_contraction
```

Machine-readable result:

- `results/kmer_sphere_v21f6e_offset_contraction.json`
