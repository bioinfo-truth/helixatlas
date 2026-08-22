# V21k ANI-cluster-disjoint qualification findings

## Decision

V21k is a completed, informative failed qualification. Nineteen of 26 frozen
gates pass. The V21j5 exact shared-suffix computation generalizes cleanly, but
the functional E0/paired caller does not retain all development-calibrated
performance and safety boundaries on the six new genome backgrounds.

No threshold or algorithm repair was performed. The pre-outcome contract was
published in commit `6e75b68` before the one-time replay.

## Design and leakage control

The source genome is the independent unit; loci, contexts, geometries, sample
types, and arms are nested. Correct and broken arms use the same read multiset.
The six complete RefSeq genomes have zero accession overlap with 292 historical
project accessions. FastANI reports no candidate-to-history hit at its 80% floor;
the maximum non-self ANI among candidates is 82.39%, below the frozen 95%
cluster boundary.

The exact same V21j5 architecture, parameters, six-genome/72-cell/144-arm panel
shape, and functional/resource gates were used without a parameter search.

## Primary results

| Endpoint | Frozen gate | V21k | Result |
|---|---:|---:|---|
| E0 truth-observable positive cells | >=25/36 | 22/36 | fail |
| narrow correct recovery | >=61.1% | 50.0% | fail |
| narrow broken recovery | descriptive | 11.1% | — |
| narrow correct-minus-broken | >=55.6 pp | +38.9 pp | fail |
| narrow clustered one-sided p | <=0.05 | 0.03125 | pass |
| wide correct recovery | >=55.6% | 66.7% | pass |
| wide broken recovery | descriptive | 44.4% | — |
| wide correct-minus-broken | >=33.3 pp | +22.2 pp | fail |
| observable correct recovery | 100% both | 91.7% / 100% | fail |
| wide no-target / broken no-target H1 | <=2% | 11.1% / 11.1% | fail |
| resource-unresolved arms | 0 | 0 | pass |

Every biological context retains a non-negative correct-minus-broken margin.
The narrow effect is directionally consistent in five genomes and zero in one,
so its exact genome-clustered sign-flip test passes despite missing the frozen
effect-size floor. Wide pairing remains positive but is weaker and has an exact
descriptive p-value of 0.125.

## Computational qualification passes

| Resource endpoint | Frozen gate | V21j5 development | V21k |
|---|---:|---:|---:|
| maximum unique suffix states | <=200,000 | 50,986 | **43,715** |
| maximum simultaneous suffix frontier | descriptive | 625 | 520 |
| maximum stored carrier objects | <=47,152 | 4,879 | 4,703 |
| maximum cell runtime | <=10 s | 2.90 s | 5.41 s |
| peak RSS | <2 GiB | 0.414 GiB | 0.466 GiB |

There is no state explosion, resource abstention, path materialization, rank
pruning, reference candidate, or carrier mutation. The largest local suffix
state count occurs in an *E. coli* narrow donor-segment arm. Donor, tandem, and
substitution maxima are 43,715, 33,305, and 19,344 respectively. This supports
the intended locality claim: work follows the complexity of one locus/factor
and is released between arms rather than accumulating across genomes.

## Failure attribution

### 1. Two replicated sequencing-error bubbles create no-target H1

The 11.1% wide no-target rate comes from exactly two of 18 cells:

- *K. pneumoniae* substitution;
- *S. enterica* tandem-repeat context.

Each contains one 21-edge connected factor supported by exactly two independent
R2 reads. Every edge is one base away from the major sequence, so this is one
shared single-base-error bubble rather than a real alternate strain path. The
frozen simulator assigns every base the same Q27 value; therefore per-base
quality cannot distinguish these particular errors. Statistical denoising using
the expected error probability and independent-read recurrence is the relevant
future plugin boundary. Insert width is not the direct cause: geometry cells use
different seeded read draws, and E0 is built before paired links.

### 2. E0 breadth is sampling-sensitive

Fourteen of 36 positive cells lack truth in E0. The largest deficits are narrow
substitution (3/6 observable), narrow tandem repeat (2/6), and wide donor segment
(3/6). This is an upstream local-observability/construction boundary; paired
links cannot recover a path absent from E0.

### 3. One observable truth is over-contracted

One narrow *S. aureus* donor-segment truth is present in E0 but rejected after
pair refinement. Only one pair opinion with members is available, below the
frozen minimum consensus of two. This is a sparse paired-evidence boundary, not
a suffix-state or resource failure.

## Interpretation and next step

V21k separates the roadmap cleanly:

1. V21j5 solves the computational state-sharing problem across new genome
   backgrounds.
2. The next development work should target local evidence calibration, starting
   with a denoise opinion that downweights replicated error bubbles without
   creating paths.
3. E0 observability and paired consensus should be audited separately; lowering
   the consensus threshold would repair one cell but risks increasing the newly
   observed no-target problem.

Because V21k outcomes are now revealed, fixes must return to development data and
use a newly frozen, cluster-disjoint panel for any later qualification.
