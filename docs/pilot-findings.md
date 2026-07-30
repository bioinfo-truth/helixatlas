# HelixAtlas pilot findings

## Core result

The pilot supports the central mechanism hypothesis: local sequence-order
information strengthens branching in alignment-free read space. Among the
tested representations, the lightweight ordered vectorizer provides the best
speed-resolution trade-off.

```text
one read
  |-- canonical k=15 CountSketch: 6144 dimensions, 80% energy
  `-- ordered k-mer pairs at lag=16: 2048 dimensions, 20% energy
                         |
                    normalize
                         |
                 fixed 128-D projection
```

The ordered-pair channel operates within one read. It does not yet encode the
link between paired-end mates.

## Controlled experiment

- Source: *Segatella copri* DSM 18205 RefSeq assembly
  `GCF_025151535.1`.
- Input: simulated paired-end 150-base reads from a 12-kilobase region.
- Perturbations: controlled Single Nucleotide Variants (SNVs), a strong
  variant tract, and a 0.2% substitution-error condition.
- Embedding inputs: read sequences only.
- Genome coordinates and strain labels: retained exclusively for evaluation
  and plot coloring.
- All representations: fixed at 8192 sketch dimensions followed by the same
  128-dimensional random projection.

## Vectorizer comparison

| Representation | Single-SNV branch ratio | Noisy sparse-branch separation | Pure-Python reads/s | Remote collision above 10 kb |
|---|---:|---:|---:|---:|
| Single k=15 | 3.000 | 0.742 | 11,074 | 0.0648% |
| **k=15 + order-lite** | **3.698** | **0.820** | **5,253** | 0.1123% |
| Multi-k | 3.089 | 0.807 | 3,612 | 0.0950% |
| Multi-k + three order lags | 3.655 | 0.824 | 1,826 | 0.2332% |

In this experiment, the lightweight vectorizer:

- improved the Single-SNV branch ratio by about 23% relative to single k=15;
- retained 99.5% of the full ordered model's noisy branch separation;
- ran 2.9 times faster than the full ordered model;
- used about 2.0 kilobytes of sparse storage per read, compared with
  5.6 kilobytes for the full ordered model; and
- preserved exact reverse-complement invariance in the test suite.

![Vectorizer metrics](../results/vectorizer_metrics.png)

The Uniform Manifold Approximation and Projection (UMAP) plot is exploratory
visual evidence rather than a detection metric:

![Vectorizer UMAP comparison](../results/vectorizer_umap.png)

## Current decision

Use `k15_plus_order16_lite` as the default research representation. Retain
single k=15 as an ultra-fast screening mode. The full multi-scale ordered
representation is not justified as the default by this pilot.

## Limits

This is a mechanism test, not evidence of a working strain caller. It uses one
short genomic region and deliberately controlled variants. It does not yet
establish:

- generalization to complete genomes or unseen natural isolates;
- detection of low-abundance organisms in complex mixtures;
- reliable abundance estimates;
- separation of closely related species, viruses, fungi, or eukaryotes;
- localization of genes, structural variants, or functional differences; or
- production throughput in a compiled implementation.

The next experiment is intentionally paused. When resumed, it should test
complete genomes, natural near-neighbor isolates, held-out references, and
low-abundance paired-end mixtures before investing in Rust or hardware-specific
optimization.
