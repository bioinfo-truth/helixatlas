# V20R preregistration: lossless oriented sphere-flow observations

Status: **frozen before implementation benchmarking and real-read outcome inspection**  
Issue: [#9](https://github.com/bioinfo-truth/helixatlas/issues/9)  
Frozen contract: `results/kmer_sphere_v20r_sphere_flow_contract.json`

## Question and claim boundary

V20R asks whether paired FASTQ observations can be represented as exact, oriented walks on an implicit universal k-mer graph while preserving all input observations needed by later algorithms. The exit claim is representation fidelity and bounded engineering cost only. V20R does **not** claim strain detection, abundance estimation, error correction, assembly accuracy, or superiority over mapping/de novo tools.

The biological sampling unit is the run/source block. Individual read pairs are technical observations, not biological replicates. Resource measurements therefore describe these files and this machine; they are not population estimates.

## Frozen representation

- Baseline `k=31`; schema permits one oriented layer with `1 <= k <= 31`. A future multi-k container may reference several layers, but V20R does not implement multi-k inference.
- A node is the unsigned two-bit code of an **oriented** k-mer (`A=0, C=1, G=2, T=3`). Reverse complements remain different coordinates unless the sequence itself makes them equal.
- A directed shift edge is the unsigned two-bit code of the oriented `(k+1)`-mer. It means “drop the first base and append the last base.” The universal graph is implicit and is never materialized.
- Each input occurrence remains an ordered paired record. Duplicate identifiers and duplicate sequences are retained as distinct occurrences, preserving multiplicity and order.
- Sequence is stored reversibly as two-bit bases plus exact positional exceptions for every character outside uppercase `ACGT` (including lowercase and IUPAC ambiguity symbols). Ambiguity splits a graph walk; no observed node or edge crosses it.
- The original header, plus line, ASCII quality string, pair identity, mate number, and record ordinal are retained. Declared library orientation and insert-distance information are metadata with explicit provenance; they are never inferred from FASTQ alone.
- The canonical store is a deterministic gzip JSON-lines stream plus a checksummed manifest. Sparse node, edge, and ordered pair-link counts are derived indexes, not substitutes for observations.
- Lossless means exact FASTQ record semantics and text (headers, sequences, plus lines, qualities, order, pairing), not byte-identical reproduction of the source gzip wrapper.

## Validation design

### Fixtures and randomized cases

Fixed fixtures cover plain and gzip input, FR/RF/FF/RR/unknown declarations, reverse-complement-distinct reads, CASAVA and `/1` `/2` names, lowercase/IUPAC bases, quality extremes, duplicate IDs/sequences, empty valid walks, and variable lengths. Deterministic randomized tests use seeds `2026081401` through `2026081404` and compare complete decoded records.

Adversarial tests cover truncation, sequence/quality length mismatch, invalid quality bytes, invalid sequence symbols, mate-ID mismatch, mate-number mismatch, unequal file length, same-file pairing, corrupt gzip/store/index payloads, altered checksums, incomplete manifests, and existing-output refusal. All must fail closed without publishing a partial target.

### Real-read blocks

The audit uses the first 400,000 pairs from each of three independently accessioned V12a3 runs, exactly 1,200,000 pairs total:

| Run | Source role | Frozen pair prefix |
|---|---|---:|
| SRR9729124 | strain-alias run Y7FG | 400,000 |
| SRR9729120 | strain-alias run Y7XP | 400,000 |
| SRR22121293 | exact-BioSample outside-both control | 400,000 |

Input sizes and MD5 values are inherited from the previously frozen V12a3 panel. Prefix selection is deterministic and was chosen before V20R outcomes. The complete sources remain unchanged; V20R does not reinterpret their biological labels.

## Frozen gates

All gates are conjunctive:

1. Exactly 1,200,000 real pairs encode, validate, decode, and rebuild into sparse flow indexes without record loss.
2. Every decoded header, sequence, plus line, quality, ordinal, mate association, and duplicate occurrence matches the selected input prefix.
3. Repeated fixture encodes and flow builds are byte deterministic; results are invariant to the frozen alternative batch size.
4. Direct small-fixture oracles exactly match oriented node, directed-edge, and ordered pair-link indexes.
5. Every malformed/corrupt case fails closed and leaves no completed target.
6. Peak resident memory is below 4 GiB for every real block.
7. Per-block throughput is at least 1,500 pairs/s for encoding, 4,000 pairs/s for decoding, and 1,000 pairs/s for flow construction.
8. Observation-store bytes are at most 4.0 times deterministic decoded gzip bytes for each real block.
9. The frozen V19 release verification and the complete repository test suite still pass.

No threshold, source prefix, or failure classification will be changed after outcome generation. A failed gate remains a V20R result and motivates a separately preregistered follow-up.

## Threat model

- **Orientation loss:** reverse-complement canonicalization is forbidden in the canonical layer; tests use strand-distinguishing sequences.
- **Graph collision:** `(k, code)` defines node identity and `(k+1, code)` defines an edge; bounds and regenerated walks are validated.
- **Ambiguity crossing:** ambiguous symbols terminate the current rolling code; walk metadata and counts are recomputed.
- **Pair corruption:** normalized IDs and mate suffixes are checked while original text is retained.
- **Partial writes:** stores and indexes are written to sibling temporary paths, checksummed, marked complete last, and atomically published.
- **Silent payload corruption:** manifests bind schema, source identity, record semantics, and every payload by SHA-256.
- **Resource explosion:** the `4^k` sphere is implicit; flow construction is streaming/chunked and only observed coordinates are persisted.
- **Unsupported evolution:** major schema mismatches fail closed; extension fields cannot change the meaning of version 1 records.

## Interpretation rule

Passing establishes a trustworthy observation substrate for future local-path solvers. It does not show that such a solver can distinguish strains. In particular, shared paths may be intrinsically non-identifying; only branch-local evidence and its surrounding flow can support a later strain-presence claim.
