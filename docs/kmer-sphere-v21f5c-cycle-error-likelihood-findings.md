# V21f5c findings: quality-weighted raw-cycle error likelihood

Issue: [#84](https://github.com/bioinfo-truth/helixatlas/issues/84)

## Decision

The correlated-cycle mechanism is implemented and independently exercised, but
the frozen confirmation formally **fails one endpoint**. Keep the mechanism as
a presence-safety improvement. Do not interpret this technical-seed panel as
V21g authorization or as fresh-genome validation.

## Why the old cycle rule failed

The old artifact gate measured read cycles after aligning observations to a
candidate repeat path. Three raw miscoding cycles could move a read to another
repeat phase, making those errors appear as dozens of candidate-coordinate
events spread across many cycles.

V21f5c instead compares the candidate and major explanations before that
expansion:

```mermaid
flowchart LR
    R[Raw paired read + qualities] --> M[Best major placement]
    R --> C[Best candidate placement]
    M --> D[Per mate/cycle log-likelihood difference]
    C --> D
    D --> W[Strongest three-cycle positive-gain window]
    W -->|at least 50% of gain| E[Correlated-cycle error compatible]
    W -->|less than 50%| G[Continue genomic-coordinate presence tests]
```

For each supporting physical molecule, the existing quality-aware placement
score is decomposed into original mate/cycle contributions. Only positive
candidate-versus-major log gains are aggregated. A candidate cannot support H1
when one three-cycle window explains at least half of that positive gain.
Window position is scanned and is not fixed to the simulator's cycles.

## Revealed V21f5b replay

All 56 V21f5b pair multisets were replayed exactly.

| Endpoint | Result |
|---|---:|
| Previously failing systematic controls | 1 |
| Failing controls suppressed | 1/1 |
| All control H1 / unique | 0 / 0 |
| Targeted identity-observable positive H1 | 8 |
| Positive H1 retained | 8/8 |
| Positive truth reports retained | 8/8 |
| Failed-control minimum three-cycle fraction | 75.0% |
| Targeted-positive maximum three-cycle fraction | 7.39% |
| Cells with a suppressed correlated-error path | 9 |
| Resource failures / identity leaks | 0 / 0 |

All eight systematic-error controls contained at least one detected correlated
path or remained H0 without a reportable path. One positive contained a
correlated alternative candidate, but another non-correlated candidate preserved
its H1. This is the intended candidate-specific behavior.

## Frozen technical-seed confirmation

The contract was frozen at SHA-256
`85685b09f5ba96a76c92c6bbc95e5bc641d87b4422ddb559ec0ce883c4807ecf`
before generating new reads. It used four genome-locus blocks, two nested
technical seeds, and 32 cells: eight positives and eight of each control type.
Systematic error windows were independently frozen at starts 25, 65, or 105.

| Endpoint | Gate | Result | Pass |
|---|---:|---:|:---:|
| Presence-observable positives | >=4 | 4 | yes |
| Observable positive H1 coverage | >=0.80 | 4/4 = 1.00 | yes |
| Observable positive truth reported | >=0.80 | 3/4 = 0.75 | **no** |
| Systematic cells exercising suppression | >=1 | 6 | yes |
| Systematic-error H1 | 0 | 0/8 | yes |
| No-target H1 | 0 | 0/8 | yes |
| Chimera H1 | 0 | 0/8 | yes |
| Control unique | 0 | 0/24 | yes |
| Observable incorrect unique | 0 | 0 | yes |
| Resource failures / identity leaks | 0 / 0 | 0 / 0 | yes |
| Peak RSS | <=2 GiB | 0.345 GiB | yes |

Six of eight systematic cells actively triggered the new classifier. The other
two were already H0 and produced no old block-eligible candidate. All three
predeclared window locations were represented, and no systematic control emitted
H1.

## Attribution of the failed truth-report gate

The failed positive was
`GCF_026015515.1_v21f5b_1`, seed `2026090202`. Its three-cycle gain fraction was
only 5.05%, so V21f5c did not suppress it; presence remained H1. The truth path,
however, was not edge-observable in its reads (`path_observable=false`). The
error-aware identity class therefore could not report the complete truth path.

The frozen endpoint used presence observability alone for both presence H1 and
identity truth reporting. That endpoint is stricter than the established V21f5a
identity-observable definition (`presence_observable AND path_observable`). Among
the three fresh rows satisfying both conditions, truth was reported in 3/3.
This is post-outcome attribution only: the frozen 3/4 result remains a formal
failure and the gate is not changed.

## Conclusions

1. Raw-cycle likelihood is the correct coordinate system for correlated
   sequencing-error attribution; candidate-aligned event cycles are distorted by
   repeat-phase realignment.
2. The mechanism generalized from development cycles 45--47 to fresh windows at
   25--27, 65--67, and 105--107, while preserving every evaluable positive H1.
3. Base quality now weights the error evidence, even when the simulator leaves
   qualities misleadingly high. A high-quality repeated miscoding event remains
   detectable through cross-fragment cycle concentration.
4. The only frozen failure is downstream identity non-observability, not presence
   regression. This reinforces the need to report presence and exact-path
   observability separately.
5. V21g remains sealed. The next independent mechanism is conditional interior
   path representation for fragments whose mates link an entrance and exit but
   do not sequence the entire intervening path.

## Artifacts

- Preregistration: `docs/kmer-sphere-v21f5c-cycle-error-likelihood-preregistration.md`
- Development: `results/kmer_sphere_v21f5c_cycle_error_likelihood_development.json`
- Frozen contract: `results/kmer_sphere_v21f5c_cycle_error_likelihood_contract.json`
- Confirmation: `results/kmer_sphere_v21f5c_cycle_error_likelihood_confirmation.json`
- Experiment runner: `kmer_sphere_v21f5c_cycle_error_likelihood.py`
