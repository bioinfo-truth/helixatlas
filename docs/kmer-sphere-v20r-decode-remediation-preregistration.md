# V20R-D1 preregistration: single-pass verified decode remediation

Status: **frozen after the initial V20R audit and before decoder modification or confirmation timing**  
Parent issue: [#9](https://github.com/bioinfo-truth/helixatlas/issues/9)  
Contract: `results/kmer_sphere_v20r_decode_remediation_contract.json`

## Trigger and preserved result

The initial V20R audit is retained unchanged at `results/kmer_sphere_v20r_sphere_flow_audit.json`. Two run blocks passed all gates. SRR22121293 failed only the preregistered decode-throughput gate: 3,879.69 pairs/s observed versus 4,000 pairs/s required. Sequence, quality, order, pairing, multiplicity, semantic digest, flow integrity, storage, memory, regression, and V19 preservation all passed. The threshold and failure classification are not changed.

## Root cause and bounded change

The decoder performs two complete payload traversals: `validate_store()` first decodes and validates every record, then `decode_store()` decodes every record again to temporary FASTQ. This is redundant work, not a representation limitation.

The only authorized optimization is to combine those traversals. During one pass, the decoder must check payload SHA-256 before iteration, ordinal continuity, multiplicity, pair ID/mate identity, sequence reconstruction, walk-coordinate regeneration, quality validity, record count, and semantic digest while writing temporary outputs. It may atomically publish only after all checks pass. No schema, codec, compression level, threshold, input prefix, or scientific interpretation may change.

## Confirmation design and gate

- Use the exact three already generated and validated observation stores, bound by hashes in the machine-readable contract. This is a targeted engineering confirmation on reused data, not a new independent validation.
- Decode every 400,000-pair store to new deterministic gzip targets, verify the complete decoded semantic digest against the store manifest, and refuse/clean partial outputs on corruption.
- Each block must retain exact semantics and reach at least 4,000 pairs/s. The original per-block 4 GiB memory ceiling remains unchanged.
- New tests must prove that corruption encountered during the combined pass publishes neither mate output and that the decoded gzip is byte deterministic.
- The full repository regression and V19 release verification must pass.

The initial failed audit remains part of the final report. A passing D1 confirmation qualifies the corrected decoder implementation but does not retroactively turn the initial run into a pass and does not add a biological claim.
