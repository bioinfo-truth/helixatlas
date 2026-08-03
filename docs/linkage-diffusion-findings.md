# Linkage-aware diffusion v1 findings

## Question

Can read pairs and exact sequence-overlap evidence pull fragmented reads into
a more coherent space while preserving only the local branch that supports a
minor strain?

The intended geometry is not a global separation of two near-isogenic
strains. Conserved reads may, and often should, remain indistinguishable. The
test therefore asks whether a local branch can be recovered at the difficult
20× total / 5× minor condition without introducing false branches in
single-strain or conserved controls.

## Frozen v1 method

The input representation is the existing
`k15_plus_order16_lite` 128-dimensional read sketch. The reference-free graph
contains:

- a mutual 10-nearest-neighbor graph with self-tuned cosine weights;
- canonical 15-mer minimizer-overlap edges (window 10, at least two shared
  minimizers, weight 0.25); and
- paired-fragment nodes linked to their two reads (weight 0.10).

The embedding uses graph feature diffusion with restart probability 0.35.
Restart preserves the original sequence signal while neighbor, overlap, and
mate edges pull linked reads closer. Unit tests verify reverse-complement
invariance, deterministic and label-blind construction, correct mate-node
links, and a reduction in mean mate distance after diffusion.

Genome coordinates and strain labels are not graph inputs. They are retained
for evaluation only. The downstream Flow–Band detector still uses the
project's existing ordered-bin oracle, so this is a mechanism validation, not
an end-to-end reference-free caller.

## Experimental design

The validation reuses the disjoint HDE06–HDE04 natural-isolate window panel:
16 development and 16 held-out 10 kb windows, stratified as conserved, low,
medium, and high local divergence. It contains 24 independently simulated
libraries:

- split: development or held-out;
- minor coverage: 0× or 5× at 20× total coverage;
- substitution error: 0.002 or 0.01; and
- three replicates per condition.

Nine embeddings were compared. Configuration and score threshold were chosen
only on development windows. The selected configuration was
`linkage_t2_d128`: two diffusion steps without dimensional reduction, with a
development-calibrated score threshold of 0.0200034.

The pre-specified advancement rule required every held-out criterion to pass
before adding local unitig nodes or running the larger experiment matrix.

## Held-out results

| Metric | Baseline | Linkage diffusion | Frozen criterion | Result |
|---|---:|---:|---:|---|
| 20×/5× sample detection | 1/6 (16.7%) | 4/6 (66.7%) | ≥90% | Fail |
| All positive-branch recall | 7/72 (9.7%) | 17/72 (23.6%) | descriptive | Improved |
| Medium/high branch recall | 7/48 (14.6%) | 17/48 (35.4%) | ≥80% | Fail |
| Branch AUPRC | 0.444 | 0.523 | descriptive | Improved |
| Single-strain specificity | 100% | 100% | ≥95% | Pass |
| Conserved false-split rate | 0/24 (0%) | 0/24 (0%) | ≤5% | Pass |
| Median truth-fragmented fraction | 0.265 | 0.429 | ≥30% reduction | Fail |

The selected embedding found only high-divergence branches: 10/12 at error
0.002 and 7/12 at error 0.01. It found 0/24 medium-divergence and 0/24
low-divergence branches. At sample level, all three low-error 5× libraries
were called, compared with only one of three high-error libraries.

A paired, minor-coverage-stratified bootstrap over held-out libraries gave
the following 95% percentile intervals for linkage diffusion minus baseline:

- branch recall: +0.069 to +0.194;
- AUPRC: +0.026 to +0.122; and
- truth-fragmented fraction: +0.133 to +0.227.

Thus the gain in ranking and recall is reproducible across these simulated
libraries, but so is the increase in within-strain fragmentation.

## Interpretation

The experiment supports the core idea only partially. Linkage-aware diffusion
can move enough local reads together to make four of six difficult samples
callable, while retaining perfect specificity in this panel. The 128-D
configuration winning over 16-D and 32-D candidates is important: aggressive
compression discards branch signal faster than graph smoothing can recover
it.

The limiting failure is not false branching. It is insufficient sensitivity
below the high-divergence stratum, combined with worse continuity. The output
read-neighbor graph has slightly more truth-local edges, but also more
cross-strain neighbors and a higher truth-fragmented fraction. Exact overlap
evidence is locus-specific but not strain-specific in homologous sequence;
diffusing it globally can merge conserved homologs while redistributing the
limited same-strain neighbor budget. That behavior is biologically acceptable
in conserved regions, but it did not yield a sufficiently coherent local
branch under the frozen metric.

## Decision and next hypothesis

The v1 advancement gate failed three of five criteria. Local unitig nodes were
therefore **not implemented**, and the full coverage/error/abundance matrix
was **not run**.

A justified v2 should first restrict smoothing to branch-relevant local
evidence rather than adding more global graph structure. The most informative
next test is a branch-conditioned topology audit: measure overlap-edge
purity, mate-edge contraction, and continuity separately inside and outside
the central divergent tract. If that shows clean within-branch paths, local
unitigs can be introduced only as short, high-confidence anchors, with
conserved unitigs explicitly allowed to join both strains. The held-out gate
should then be repeated before expanding the matrix.

## Reproduction

```bash
uv sync --locked
uv run python -m unittest discover -v
uv run python linkage_diffusion_validation.py --outdir results
```

Primary artifacts:

- `results/linkage_diffusion_validation.json`
- `results/linkage_diffusion_metrics.png`
- `results/linkage_diffusion_resources.json`
