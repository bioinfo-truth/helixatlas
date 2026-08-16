# V21f4a2 findings: sphere-branch path decomposition

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4a2 **passes all frozen development-only feasibility gates**. A
candidate-free sphere graph can locate observed local bifurcations, project the
fragment matrix onto their path neighborhoods, and recover substantially more
source structure than global NMF. Reserved heldout remained sealed.

This validates a representation mechanism, not a strain caller. Known source
paths and labels were opened only after fitting for evaluation, and no-target
branches are not interpreted as strains.

## Frozen result

The selected configuration was `branch_r20_g1.0`: a 20-shift branch radius and
graph regularization weight 1.0. Selection prioritized correct-minus-broken
separation before absolute accuracy, as frozen.

| Endpoint | Result | Frozen gate | Pass |
|---|---:|---:|:---:|
| Matched eligible cells / genomes | 32 / 6 | >=18 / 6 | yes |
| Correct-link balanced source accuracy | 84.3% | >=75% | yes |
| Broken-link balanced source accuracy | 69.5% | descriptive | — |
| Correct-minus-broken accuracy | +14.8 pp | >=+5 pp | yes |
| Distinct major/alternate factor decoding | 84.0% | >=75% | yes |
| Accuracy gain over locked V21f4a global NMF | +19.1 pp | >=+5 pp | yes |
| Deterministic | yes | required | yes |
| Peak RSS | 0.346 GiB | <2 GiB | yes |

All twelve frozen radius/weight combinations were evaluated and retained. Every
configuration covered 32 matched cells across all six genomes. Correct-link
accuracy ranged from 81.1% to 85.9%, pairing gain from 11.8 to 14.8 points, and
distinct-factor decoding from 72.2% to 91.7%.

## What caused the improvement

The main improvement comes from **branch projection**, not graph smoothing by
itself. At radius 20, graph weights 0 and 0.1 both reached 84.4% correct-link
accuracy and +14.4-point pairing gain. Weight 1.0 slightly reduced correct
accuracy to 84.3% but reduced broken-link accuracy more, producing the selected
+14.8-point contrast.

This distinction matters:

- Laplacian smoothing on the full pathlet graph makes factors locally smooth but
  still lets both factors cover the same common backbone.
- Sphere-branch projection removes most coordinate/coverage variation before
  decomposition and retains precisely the local walks capable of distinguishing
  paths.
- Paired mates remain in one fragment row, so distant branch-local pathlets can
  vote together without inventing sequence through an unobserved gap.

The effective algorithm is therefore:

```text
paired fragments -> replicated pathlets -> observed single-shift sphere graph
                 -> bifurcation/convergence neighborhoods
                 -> graph-constrained non-negative path factors
```

Graph construction is O(4V+E): each pathlet has only four possible forward
single-base successors. Every retained feature and edge remains directly
decodable to DNA.

## Where it works and where it remains weak

The selected configuration performed best on abutting fragments: 94.0% source
accuracy, 100% distinct-path decoding, and a +22.6-point correct-pair advantage.
Tandem-repeat cells also reached 92.3% accuracy and 100% decoding. This is
consistent with V21f3's finding that a local major-path basin is especially
relevant in repeats.

Gapped fragments remain the boundary. Narrow-gapped cells reached 71.1% and
wide-gapped cells 67.8%; their pooled correct-minus-broken differences were only
+1.8 and -1.2 points. Thus local graph topology can identify a branch, but it
does not by itself determine which distant branch segments belong to the same
physical fragment path. Insert-length likelihood and multi-pair consistency are
still required.

The context-level source accuracies were 81.6% substitution, 92.3% tandem repeat,
and 76.3% donor segment. Results were development-only, synthetic, at 4x alternate
depth, and evaluated on source-informative fragments.

## No-target interpretation

Only 2/54 no-target cells had a factorizable projected branch, versus the global
V21f4a NMF which forcibly produced two factors in every no-target cell. Both
were donor-segment gapped cells and allocated 34--39% mass to the smaller factor.
They demonstrate why a graph branch is a candidate-generation event, not proof of
a second strain. A valid caller still needs a background/error state and null
calibration.

## Decision

Sphere-path-constrained decomposition is feasible and should be retained as the
candidate-free branch-local front end. The next V21f4b implementation should not
report its factor count. Instead it should:

1. use projected branch neighborhoods to define the same eligible fragment set
   for every candidate;
2. decode each factor into candidate path basins;
3. score every eligible fragment against major, alternate, and explicit
   background/error states;
4. connect separated branch neighborhoods with orientation, insert distribution,
   and multiple-pair consistency;
5. calibrate against the two observed no-target branch cases and the full
   path-length/candidate-multiplicity null panel.

This result supports the conceptual claim that the sphere representation can
recover shared path information efficiently. It does not yet prove exact path
reconstruction, abundance estimation, or production-grade specificity.

## Artifacts

- preregistration:
  `docs/kmer-sphere-v21f4a2-sphere-path-decomposition-preregistration.md`
- frozen contract:
  `results/kmer_sphere_v21f4a2_sphere_path_decomposition_contract.json`
- complete development rows:
  `results/kmer_sphere_v21f4a2_sphere_path_decomposition_development.json`

