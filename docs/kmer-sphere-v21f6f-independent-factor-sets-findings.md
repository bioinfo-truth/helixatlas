# V21f6f independent overlapping factor-set findings

Issue: [#102](https://github.com/bioinfo-truth/helixatlas/issues/102)

## Outcome

V21f6f passed all 11 gates in its **revealed small mechanism test**. Starting
from four ungrouped materialized paired fragments, quality-aware denoise exposed
six pairwise pathlet proposals. The new organizer retained all three maximal
ways to divide those proposals into two factors without reusing a molecule.

Every retained factor set:

- used four distinct physical molecules;
- formed a connected overlap component in sphere-path coordinates;
- retained the simulated truth and excluded the major path;
- contracted its standalone offset state product to about 9%; and
- changed no hard membership, used no reference or rank pruning, and emitted no
  unique sequence or presence call.

The clearer name for the object is **source-disjoint overlapping factor set**
(独立重叠因子组), not “factor cover.” It covers one locally relevant path region,
not the genome and not sequencing depth.

## Representation and algorithm

```mermaid
flowchart LR
    R[ungrouped paired fragments] --> P[quality-aware pairwise pathlet proposals]
    P --> M[molecule graph: proposal uses two molecule vertices]
    P --> S[sphere interval graph: path intervals overlap]
    M --> X[enumerate source-disjoint matchings]
    S --> X
    X --> A[retain every maximal connected matching]
    A --> E[one joint path equivalence per matching]
```

A pairwise proposal is not yet an independent vote: proposals `AB` and `AC`
reuse molecule `A`. A valid set must satisfy two different graph constraints:

1. **Molecule matching:** no physical molecule ID occurs in more than one factor.
2. **Path connectivity:** the selected factors form a connected graph under
   overlap of their possible sphere-path intervals.

The exact bounded implementation enumerates all subsets meeting both rules and
keeps every inclusion-maximal set. It never chooses the highest-scoring matching.
Exact duplicate read pairs are collapsed before proposal generation. Pair count,
total pairwise candidate states, input factors, candidate subsets, and output
sets all have explicit bounds; overflow returns abstention instead of truncation.

## Positive result

Four 180 bp fragments were materialized at starts 30, 40, 50, and 60 from one
alternate path, with 100 bp paired reads and eight substitution events. All six
molecule pairs passed the existing V21f6c quality/geometry gates. A complete
four-vertex proposal graph has exactly three perfect matchings, and all three
were retained.

| matching alternative | standalone offset states | joint states | retained ratio | truth | major |
| --- | ---: | ---: | ---: | --- | --- |
| 1 | 374 | 34 | 0.0909 | yes | no |
| 2 | 374 | 35 | 0.0936 | yes | no |
| 3 | 289 | 27 | 0.0934 | yes | no |

Thus the matching layer does not merely prevent pseudoreplication. It delivers
the source-independent overlapping factors needed by V21f6e, and their joint
sphere compatibility removes roughly 90.6%–90.9% of the independent offset
combinations. The three different molecule matchings agree on the biological
membership queried here even though their internal state counts differ slightly.

## Negative and safety controls

| control | proposal factors | emitted factor sets | result |
| --- | ---: | ---: | --- |
| three-molecule triangle | 3 | 0 | no two independent edges exist |
| two source-disjoint but disjoint-path factors | 2 | 0 | no path relation exists |
| four molecules plus one exact duplicate | 6 | 3 | duplicate removed before matching |
| candidate-subset overflow | 5 inputs | 0 | explicit resource abstention |

Input reversal reproduced identical proposals, factor sets, and audits. The
V21f6c–V21f6e result and findings artifacts retained their hashes.

## Interpretation

This closes the gap between “the same read overlaps several others” and
“several independent read pairs jointly constrain a sphere path.” A connected
overlap component alone is insufficient because it can count one molecule many
times. The matching constraint makes molecular independence structural rather
than a later score correction.

Preserving all three matchings is also important. They are alternative
explanations of the same observations, not three independent votes and not three
separate strain detections. The current result represents each matching with its
own joint path equivalence. The next representation step is an **outer union of
equivalences**: a path should remain possible if any valid matching explains it,
while agreement across matchings can be reported without multiplying evidence.

The computation still depends on the number of local proposal edges rather than
the number of reference strains. However, this prototype reruns denoise for each
molecule pair and enumerates subsets exactly. Those choices are useful for a
small auditable mechanism test but are not the production algorithm. A scalable
version should reuse a single proposal index and enumerate maximal matchings by
connected conflict-graph components, retaining the same no-rank and explicit-
abstention semantics.

## Boundary and next step

This is one synthetic equal-length substitution locus, not a sensitivity,
specificity, abundance, or resource-scaling estimate. It does not harden soft
evidence or authorize a presence call. V21g remains sealed.

The next small step should unify the three matching-specific results into one
outer path-language equivalence and verify three contracts: union membership,
agreement/disagreement annotations across matchings, and no evidence
multiplication when alternatives reuse the same molecules. After that, proposal
indexing and matching enumeration can be optimized before a broader real-read
panel is attempted.

Reproduce with:

```bash
uv run python kmer_sphere_v21f6f_independent_factor_sets.py
uv run python -m unittest tests.test_factor_sets \
  tests.test_v21f6f_independent_factor_sets
```

Machine-readable result:

- `results/kmer_sphere_v21f6f_independent_factor_sets.json`
