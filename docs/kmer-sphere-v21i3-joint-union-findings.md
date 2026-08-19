# V21i3 factor-scoped joint-union findings

Issue: [#107](https://github.com/bioinfo-truth/helixatlas/issues/107)

## Decision

V21i3 passes every frozen development gate. It retains the joint-union
representation and factor-scoped paired consensus as the next sphere-path
carrier, and authorizes design of a new genome-disjoint qualification panel.

This remains a development result. The V21i and V21i2 full outcomes and three
targeted mechanism-rule iterations were already visible before the V21i3 full
contract was frozen. No independent confirmation is claimed, and all six V21g
reserved genomes remained sealed.

## Representation

The path class now has two explicit logical levels:

1. Replicated non-major sphere edges are grouped into weakly connected local
   factors. Individually compatible factors form an outer Boolean union.
2. A paired link is submitted only to factors touched by one of its selected
   mate segments. Within each factor, one graph/filter traversal finds the
   maximum jointly satisfiable links. The factor survives only if at least two
   links and at least 80% of its relevant links can coexist.

Thus alternatives remain alternatives and do not multiply support:

`E = union over local factors (local factor intersection factor-scoped paired consensus)`

The graph carrier remains shared and immutable. No candidate strain, complete
path, or paired-link subset is enumerated.

## Why the intermediate V21i2 result failed

V21i2 correctly replaced the global AND over mutually exclusive local factors
with an outer union, increasing truth-observable `E0` cells from 21 to 22. Its
paired layer, however, also used an existential union: any compatible pair of
links could retain a path.

That rule admitted accidental subsets from broken pairing:

| Metric | V21i baseline | V21i2 existential union |
|---|---:|---:|
| E0 truth-observable cells | 21 | 22 |
| Narrow correct | 61.1% | 66.7% |
| Narrow broken | 5.6% | 50.0% |
| Narrow margin | +55.6 pp | +16.7 pp |
| Wide correct | 55.6% | 55.6% |
| Wide broken | 22.2% | 38.9% |
| Wide margin | +33.3 pp | +16.7 pp |

V21i2 therefore failed its frozen narrow and wide margin nonregression gates.
The result and contract are retained as a negative architecture control rather
than overwritten.

## V21i3 primary result

| Geometry | Correct pairing | Broken pairing | Margin |
|---|---:|---:|---:|
| Narrow | 66.7% | 11.1% | +55.6 pp |
| Wide | 55.6% | 22.2% | +33.3 pp |

Relative to V21i, narrow correct recovery gains 5.6 percentage points while its
pairing margin is preserved. Wide recovery and margin are unchanged. Truth is
retained for 100% of pair-independent observable cells in both geometries.

| Geometry / context | Correct | Broken | Delta |
|---|---:|---:|---:|
| Narrow / donor segment | 66.7% | 16.7% | +50.0 pp |
| Narrow / substitution | 83.3% | 16.7% | +66.7 pp |
| Narrow / tandem repeat | 50.0% | 0.0% | +50.0 pp |
| Wide / donor segment | 50.0% | 50.0% | 0.0 pp |
| Wide / substitution | 50.0% | 16.7% | +33.3 pp |
| Wide / tandem repeat | 66.7% | 0.0% | +66.7 pp |

Every context remains nonnegative. Wide donor linkage remains the expected
non-identifiable boundary: correct and broken pairing both retain 50%.

No-target H1 and measured chimera H1 are both zero in each geometry. There are
no wrong exact calls, reference candidates, rank-pruning events, source reuse,
or resource-unresolved arms.

## What the one recovered E0 cell means

The newly observable cell is the narrow tandem-repeat locus from
`GCF_009493705.1`. Its 75 replicated specific edges separate into three mutually
exclusive local sphere factors. The former global AND rejected the truth; the
outer union retained the truth-containing factor.

For that factor, correct pairing supplied four relevant links and all four could
coexist with truth. Broken pairing could jointly satisfy only two of four, below
the frozen 80% consensus gate. This is the intended collaboration between local
read evidence and remote paired evidence.

Fourteen of 36 positive cells remain upstream-unobservable:

- ten have no replicated specific edge;
- three contain truth-specific edges but the observed graph is missing a short
  connecting segment; and
- one contains a replicated factor that is not part of the exact truth path.

Joint union should not manufacture paths for these cases. The next
representation problem is an implicit, bounded sphere bridge for the three
short carrier gaps, while the zero-edge cells remain a data-observability limit.

## Computation and storage

| Quantity | V21i | V21i2 | V21i3 |
|---|---:|---:|---:|
| Maximum graph states | 610 | 610 | 610 |
| Maximum E0 alternatives | 1 implicit | 3 | 3 |
| Maximum paired output alternatives | 1 | 36 | 3 |
| Maximum visited filter states | 37,989 | 482,051 | 47,153 |
| Maximum cell runtime | 3.11 s | 5.81 s | 1.18 s |
| Peak RSS | 0.395 GiB | 0.386 GiB | 0.400 GiB |
| Concrete paths materialized | 0 | 0 | 0 |

V21i3 removes the combinatorial paired-subset loop. Its work depends on observed
local factors and relevant link filters. The maximum persistent alternative
count is three, and graph size is unchanged after every merge.

## Interpretation and next step

The result supports a plugin-friendly path-equivalence design: a local factor,
paired-link, quality/denoise, reference, or long-read plugin can publish a
provenance-scoped opinion; the merger performs intersection within one
explanation and union across mutually exclusive explanations. The output remains
a path equivalence class and never needs a ranked strain list.

The next development experiment should implement an implicit bounded bridge
between observed sphere factor endpoints. It must add uncertainty, not a guessed
sequence: a bridge represents all shift-valid paths within a frozen gap bound,
then local factors and paired consensus contract it. The first audit should use
only the three known short-gap cells plus matched no-target controls. A new
genome-disjoint qualification should remain sealed until that representation and
its resource bounds are frozen.

Machine-readable artifacts:

- [V21i2 failed contract](../results/kmer_sphere_v21i2_joint_union_contract.json)
- [V21i2 failed replay](../results/kmer_sphere_v21i2_joint_union_development.json)
- [V21i3 frozen contract](../results/kmer_sphere_v21i3_factor_scoped_consensus_contract.json)
- [V21i3 full replay](../results/kmer_sphere_v21i3_factor_scoped_consensus_development.json)

