# V20R lossless oriented sphere-flow findings

Issue: [#9](https://github.com/bioinfo-truth/helixatlas/issues/9)  
Observation schema: `helixatlas.sphere-observations/1.0`  
Flow schema: `helixatlas.sphere-flow/1.0`  
Baseline: oriented `k=31`

## Decision

V20R qualifies the corrected sphere-flow implementation as a lossless, deterministic, resource-bounded **observation layer**. Across three source-blocked runs and exactly 1,200,000 real read pairs, every header, sequence character/case/IUPAC ambiguity, plus line, quality, ordinal, duplicate occurrence, pair ID, and mate association survived encode/decode with an identical semantic SHA-256. The implicit graph and its observed sparse indexes validated exactly, while V19 remained unchanged.

This decision includes an important qualification. The initial frozen audit failed one engineering gate: SRR22121293 decoded at 3,879.69 pairs/s against a 4,000 pairs/s floor. That result remains immutable and is not reclassified. A separately preregistered D1 remediation combined a redundant validate-then-decode double traversal into one fully validating traversal. Reusing the same hash-locked stores, all three blocks then passed at 5,907–6,266 pairs/s without changing schemas, codec, thresholds, data, or failure semantics.

V20R makes no strain-calling, abundance, assembly, or published-tool superiority claim. It establishes that future local-branch algorithms can consume a representation that has not discarded the required observations.

## What was implemented

- An exact two-bit sequence codec with positional exceptions for lowercase and IUPAC symbols.
- Oriented node identity; reverse complements are not canonicalized in the canonical layer.
- Directed shift edges encoded by oriented `(k+1)`-mers; ambiguity terminates a walk so no edge crosses it.
- Ordered paired records retaining original FASTQ text fields, quality, multiplicity, mate identity, and declared orientation/insert constraints with explicit provenance.
- Deterministic gzip JSONL stores with source/payload SHA-256, semantic digest, schema version, and atomic publication.
- Sparse sorted `uint64` node/edge counts and ordered R1/R2 endpoint links, built in chunks without materializing the `4^k` universe.
- Strict validators and CLI/API operations covering encode, decode, store validation, flow build, and flow validation.
- Random/property, oracle, determinism, batch-invariance, malformed-input, checksum-corruption, semantic-corruption, and partial-publication regressions.

## Real-read results

Each row is one run/source block, not an independent biological performance replicate.

| Run | Pairs | Node observations | Unique nodes | Edge observations | Unique edges | Encode pairs/s | Initial decode pairs/s | D1 decode pairs/s | Flow pairs/s | Store/gzip | Peak RSS GiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SRR9729124 | 400,000 | 95,968,845 | 18,731,443 | 95,168,541 | 18,795,469 | 7,427 | 4,055 | 6,195 | 5,608 | 1.398 | 1.656 |
| SRR9729120 | 400,000 | 95,966,016 | 17,836,766 | 95,165,662 | 17,894,821 | 7,424 | 4,052 | 6,266 | 5,617 | 1.396 | 1.656 |
| SRR22121293 | 400,000 | 96,800,000 | 23,807,808 | 96,000,000 | 23,918,864 | 6,926 | **3,880 (fail)** | 5,907 | 5,418 | 1.347 | 2.038 |

The three stores total 334.5 MB versus 243.1 MB for deterministic decoded FASTQ gzip, an aggregate ratio of 1.38. The derived flow indexes total 1.97 GB. They are roughly 5.8–6.0 times their canonical stores and must therefore remain rebuildable caches rather than the only copy of the observations.

The initial and remediation audits are visualized separately so the failure is not hidden:

![Initial V20R audit](../results/kmer_sphere_v20r_sphere_flow_audit.png)

![V20R-D1 decode remediation](../results/kmer_sphere_v20r_decode_remediation.png)

## Key findings

### 1. The sphere is a faithful coordinate system, not a clustering shortcut

The representation is exactly reversible and orientation-preserving, but the point cloud remains intrinsically sparse. Within each run, only about 18.6–24.6% of node observations are distinct, yet that still means 17.8–23.8 million observed node coordinates per 400,000 pairs. A global 2-D projection cannot be expected to make unrelated reads meaningfully adjacent without imposing a template or a strong prior.

This supports the earlier conceptual distinction: shared paths establish background compatibility, while only coherent branch-local paths can establish strain-specific evidence. V20R preserves both; it does not decide between them.

### 2. Pair linkage survives without pretending FASTQ contains genomic truth

Every pair has ordered endpoint coordinates for R1 and R2, and the canonical record retains both complete walks. Declared FR/RF/FF/RR and insert constraints are preserved, but remain `unknown` when not supplied. The layer does not infer genomic orientation or insert size from read names alone.

### 3. Ambiguity and errors remain visible

Lowercase/IUPAC characters and qualities are lossless. Ambiguities split graph walks, preventing false directed edges across unknown sequence. A future likelihood layer can use quality values without changing the canonical observations. Error-derived singleton nodes are not silently removed; this partly explains the large sparse indexes and is necessary for a lossless boundary.

### 4. Failure-closed decoding need not require a double pass

The initial audit revealed that duplicate validation work left almost no throughput margin and failed on the third run. D1 shows that checksum verification, record validation, semantic hashing, temporary output, and atomic publication can be performed in one traversal. Mean decode throughput rose from 3,996 to 6,123 pairs/s, a 1.53-fold improvement, while the semantic digests stayed exact.

### 5. The implementation does not disturb the production caller

V20R lives in the separate `helixatlas_sphere` research package and uses `python -m helixatlas_sphere.cli`. It does not alter the V19 marker database, caller, CLI, dependency lock, or release manifest. All 215 repository tests pass after D1, and all 14 V19 release-manifest artifacts retain their frozen hashes.

## Threat-model outcome

| Threat | Control and result |
|---|---|
| Reverse-complement/orientation loss | Oriented codes remain distinct; oracle regression passed |
| Coordinate collision | `(k, node code)` and `(k+1, edge code)` regenerated and validated |
| False edges through ambiguity | Rolling walk resets; ambiguity fixtures passed |
| Pair/order/multiplicity loss | Per-occurrence ordinal and mate identity round-tripped for all 1.2M pairs |
| Payload or semantic corruption | SHA-256 and semantic-digest corruption failed closed |
| Partial output | Temporary sibling outputs were removed; incomplete targets were never published |
| Batch-dependent index | Alternative fixture batch sizes produced byte-identical arrays/manifests |
| Universal-graph memory explosion | Only observed coordinates were stored; peak RSS remained 2.038 GiB |

## Limitations

- The real-read exercise validates engineering fidelity and scale, not biological sensitivity or specificity.
- Prefixes cover 400,000 pairs per run rather than the full source runs.
- Determinism across batch sizes is exhaustively checked on fixtures, not by rebuilding the multi-gigabyte real indexes twice.
- Flow arrays are exact but storage-heavy; no delta encoding, minimizer partitioning, or quality-weighted view is implemented.
- One `k` is active per store. The schema leaves a multi-k extension boundary, but V20R does not test it.
- The pair-link index stores navigation endpoints; reconstruction must return to canonical ordered walks for all internal sequence and quality evidence.
- D1 confirmation reused revealed engineering stores and is therefore a targeted remediation check, not an independent heldout validation.

## Recommended next step

Proceed to V21 / Issue #10: a preregistered local entrance-to-exit path reconstruction experiment against targeted de novo assembly. It should consume V20R stores without modifying them and test the first real algorithmic claim:

1. define local branch neighborhoods from training/reference genomes before heldout outcomes;
2. reconstruct ordered paths using directed node/edge flow, full read walks, qualities, and pair links;
3. compare exact sequence recovery, edit distance, branch recall, false paths, low-support behavior, runtime, and memory against a task-matched de novo baseline;
4. block evaluation by genome and mixture, not by read;
5. retain `non_identifiable` when shared paths do not contain enough branch-local information.

In parallel, derived-index engineering can add deterministic partitioning and delta/compressed counts to reduce the current ~2 GB flow footprint. That optimization must remain reversible from the canonical store and must not become a lossy biological filter.
