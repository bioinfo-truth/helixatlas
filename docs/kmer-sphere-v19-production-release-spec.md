# V19 production release specification

Issue: [#7](https://github.com/bioinfo-truth/helixatlas/issues/7)

Status: frozen before release regression, benchmarking, or tagging.

## Purpose

V19 packages the unchanged V18-validated `sparse_o8_t8_c050` caller. It does not tune markers, thresholds, or the operating envelope. The biological unit remains a genome; technical FASTQ realizations are nested observations, not independent biological replicates.

## Frozen release contract

- Release: `1.0.0`; output schema: `1.0`.
- Targets: HDE04 and HDE06.
- Evidence: at least eight occupied branch anchors, at least eight total phased fragments, and no anchor contributing more than 50% of support.
- Supported inputs: paired-end 150 bp; declared reporting target-depth floor at least 0.5x; declared substitution error from 0 through 2%; declared insert size exactly 250, 350, or 500 bp; context `outside_background` or `opposite_neighborhood_10x`. The reporting floor is the abundance threshold being assayed, not a circular estimate of the unknown organism's true abundance.
- Any missing or unsupported operating metadata suppresses calls and returns `abstain_unsupported`. It must never be interpreted as a negative.
- Declared operating metadata are validated, not inferred. Upstream provenance remains an operator responsibility.
- Malformed, truncated, empty, count-mismatched, or identifier-mismatched paired FASTQ is an input error, not an abstention or negative.

## Release gates

1. Frozen V8 marker, V8b caller, V17 envelope, and V18 validation hashes reconcile.
2. Marker database integrity and uniqueness checks pass.
3. Positive and negative regression fixtures reproduce their frozen outputs; unsupported cases suppress calls.
4. Malformed-input tests fail closed with a structured error and nonzero exit status.
5. Repeated API and CLI runs are byte-deterministic.
6. Production outputs agree with the frozen V18 blind calls on the full 67-library panel.
7. Single-process throughput is at least 10,000 read pairs/s and peak RSS remains below 2 GiB on the benchmark host.
8. Two clean wheel builds using the same source epoch have identical SHA-256 digests.
9. Monitoring and rollback procedures are executable and documented.

All gates must pass before the annotated `strain-caller-v1.0.0` tag is created. A failed gate blocks the tag; it does not authorize threshold repair on V18/V19 outcomes.

## Threat and failure-mode boundary

- False certainty outside the validation envelope is controlled by explicit abstention.
- File corruption and accidental marker drift are controlled by SHA-256 validation.
- Pairing corruption and partial transfers are controlled by strict record, identifier, sequence, and quality validation.
- Metadata misstatement cannot be detected from FASTQ alone; outputs label these fields as operator-declared.
- The release is specific to its two frozen strain neighborhoods and is not a general taxonomic classifier.
- Monitoring detects operational drift but does not automatically redefine the scientific baseline.
- V18 uncertainty remains: 8 independent HDE04 positives, 16 independent negatives, and no new independent HDE06 genome.
