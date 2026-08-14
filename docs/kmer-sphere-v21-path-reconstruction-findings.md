# V21 local path reconstruction findings

Issue: [#10](https://github.com/bioinfo-truth/helixatlas/issues/10)  
Solver: `helixatlas_path 0.1.0`  
Frozen representation dependency: V20R  
Production rollback baseline: `strain-caller-v1.0.0`

## Decision

V21 **fails its conjunctive heldout exit gate**. The current local sphere solver must not be promoted to V22 multi-strain quantification, and no reconstruction advantage over targeted de novo is supported.

The negative result is informative. V20R preserved the input reads exactly, but that alone did not make a correct entrance-to-exit alternate path identifiable at 0.1–1x. Two limits appeared simultaneously:

1. most low-depth samples never observed every true path edge, so no observed-edge method could spell the exact sequence;
2. even when every true edge was present, the current bounded beam/ranking solver frequently failed to select and spell it, especially for repeats and donor-segment proxies.

V19 and V20R remain unchanged. This is an inference-layer failure, not a lossless-representation failure.

## Frozen design

- Eight checksum-locked genomes: four development and four one-time heldout, blocked across prior panel categories.
- Three non-overlapping local units per genome: substitution tract, tandem-repeat proxy, and donor/HGT proxy.
- Dominant path at 10x; alternate at 0.1x, 0.25x, 0.5x, or 1x.
- Errors at 0.2% or 1%; mean inserts of 250 or 500 bp; two nested seeds; paired two-strain and no-target samples.
- Genome is the independent unit. Loci, factorial cells, seeds, pairs, and reads are nested technical observations.
- Both methods received identical reads, `k=21`, entrance/exit nodes, and path-length bound. Neither received the internal alternate truth.

Development selected `k21_c1_b16_f2_m0.00_p1` for sphere and `k21_c2_b32_f1_m0.00_p0` for the count-pruned targeted de novo baseline before heldout was opened.

## Heldout results

| Endpoint | Sphere | Targeted de novo | Broken-link sphere | Frozen sphere gate |
|---|---:|---:|---:|---:|
| Genome-macro exact recovery, depth ≥0.5x | 0.52% | 2.08% | 1.04% | difference ≥ −10 pp; pass narrowly |
| Minimum per-genome exact recovery at 1x | 0% | 0% | 0% | ≥20%; **fail** |
| Chimera rate among reports | 0% | 0% | 0% | ≤2%; pass |
| No-target false-alternate rate | 4.17% | 1.56% | 4.17% | ≤2%; **fail** |
| 0.1x exact-or-abstain | 93.75% | 95.83% | 93.75% | ≥80%; pass |
| Mean runtime per cell | 12.0 ms | 9.7 ms | 11.3 ms | descriptive |
| Peak RSS | 0.304 GiB | — | — | <2 GiB; pass |

Correct pairing did not help: broken-link exact recovery was 1.04% versus 0.52% with correct links, so the preregistered “paired not worse” gate failed. The observed difference is tiny in absolute terms, but its direction directly rejects the current pair-ranking hypothesis.

The nominal non-inferiority margin passed because the allowed margin was 10 percentage points and both methods were near the floor. It cannot rescue the study: per-genome recovery, no-target specificity, and pair-ablation gates failed, and superiority was not supported.

![V21 heldout summary](../results/kmer_sphere_v21_path_reconstruction_summary.png)

## Post-hoc observability decomposition

This diagnostic was specified only after the heldout failure and does not change any primary gate.

| Alternate depth | Mean truth edges observed | Complete true path observable | Sphere exact recovery | Exact given complete observability |
|---|---:|---:|---:|---:|
| 0.1x | 20.8% | 2.1% | 0% | 0% |
| 0.25x | 29.9% | 6.2% | 0% | 0% |
| 0.5x | 34.5% | 9.4% | 1.0% | 11.1% |
| 1.0x | 50.1% | 28.1% | 0% | 0% |

The low complete-observability rates establish a hard sampling ceiling: pair coordinates constrain where two reads belong but cannot recover unsequenced insert bases. However, the 1x result also exposes a solver gap—27 of 96 cells had every truth edge observed, yet none was reconstructed exactly.

Across all depths, sphere exact recovery was 0.78% for substitution tracts and 0% for tandem-repeat and HGT proxies. The current simple-path beam forbids revisiting nodes, so it cannot represent copy-number traversal through repeated k-mer nodes correctly. For donor proxies, low-count truth paths were commonly lost behind higher-depth/error alternatives or failed the fragment rule.

## Interpretation of the three hypotheses

1. **Ordered sphere-flow spells the correct local branch:** not supported in the tested 0.1–1x envelope. Exact recovery was too rare and absent in multiple genomes.
2. **Pair constraints reduce ambiguity/chimeras:** not supported for the current scoring rule. Chimeras were already zero, and broken links did not reduce exact recovery.
3. **Low-coverage targeted reconstruction is non-inferior to de novo and may recover more branches:** the broad numerical margin passed, but the absolute floor and other failed gates make this scientifically uninformative. No advantage is supported.

## What V21 does establish

- V20R can feed an oriented local graph without losing paired observations.
- Explicit `non_identifiable` is the dominant and appropriate low-depth outcome.
- Exact path reconstruction requires separating edge observability from path selection; a single aggregate recovery metric hides these two failure modes.
- Pair links are constraints, not sequence. They cannot close an unobserved interval without a template/prior.
- Repeat traversal requires a graph state that permits supported cycles/copy number rather than a simple-node path.

## Limitations

- Entrance and exit were supplied. Whole-genome locus discovery was not tested.
- Variant contexts were deterministic genome-derived proxies, not independently observed natural strain mixtures.
- The baseline was an internal conventional count-pruned targeted de Bruijn graph, not SPAdes/MEGAHIT. Published-tool comparison remains for V26.
- Only four heldout genomes and two nested seeds were used; cell counts must not be interpreted as biological replication.
- The post-hoc observability analysis is explanatory, not confirmatory.
- The direct solver API is a research prototype; invalid-input hardening beyond the validated V20R store boundary was not a promotion gate because promotion already failed.

## Recommended route

Pause V22. A separately preregistered V21b should first test whether the inference boundary can be moved:

1. add 2x, 5x, and 10x alternate depths so information-limited and solver-limited regions can be estimated separately;
2. report recovery conditional on full edge observability as a co-primary diagnostic;
3. replace simple paths with quality-weighted read threading that supports repeat cycles and explicit copy-number states;
4. use pair likelihood to eliminate incompatible paths, never to fill missing sequence;
5. add a real targeted assembler such as SPAdes with frozen version/parameters on identical extracted reads;
6. require meaningful absolute recovery before applying a non-inferiority margin.

Until such a follow-up passes on new heldout genomes, V20R remains a qualified observation substrate and the V21 solver remains research-only.
