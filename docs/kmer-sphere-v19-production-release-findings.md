# V19 production release findings

Issue: [#7](https://github.com/bioinfo-truth/helixatlas/issues/7)  
Release: `strain-caller-v1.0.0`  
Caller: `sparse_o8_t8_c050`  
Output schema: `1.0`

## Decision

V19 passes all frozen release gates. The unchanged V8b caller, V17 operating envelope, and global V8 marker database are ready for a controlled, versioned HDE04/HDE06 production release. V19 does not promote the V15 flank feature, change thresholds, expand the supported envelope, or add a new biological accuracy claim.

The release is safe in the narrow operational sense established here: it is deterministic, checksum-locked, strict about paired FASTQ integrity, explicit about unsupported inputs, observable, package-reproducible, and reversible. It remains a two-neighborhood caller with the biological limitations inherited from V18.

## Frozen components

- 249 branch anchors and 10,553 unique 31-mer markers: 108 HDE04 anchors/4,452 markers and 141 HDE06 anchors/6,101 markers.
- Evidence rule: at least eight occupied anchors, at least eight phased fragments in total, and maximum single-anchor fraction no greater than 0.50.
- Envelope: PE150; reporting target-depth floor at least 0.5x; substitution error no greater than 2%; insert size 250, 350, or 500 bp; context `outside_background` or `opposite_neighborhood_10x`.
- Marker database SHA-256: `f31859d5ac5e4d586b5586a20d4cb3b516505b9907348f544f02350cfcff6907`.
- Stable API/CLI output carries release and schema versions, final and raw candidate calls, full target evidence, nonzero anchor counts, paired-record count, observed read lengths, input hashes, declarations, integrity state, and abstention reasons.

The release manifest also hashes the caller, CLI, monitoring code, schema, dependency lock, marker database, and positive/negative regression FASTQs. The runtime validates the code-adjacent scientific artifacts before reading a sample.

## Release-gate results

| Gate | Result |
|---|---:|
| Marker database and packaged release integrity | pass |
| HDE04 positive fixture | HDE04 called |
| Negative fixture | no call |
| Unsupported positive fixture | raw HDE04 evidence retained; final call suppressed |
| Malformed paired FASTQ | rejected without scientific result |
| Repeated API output | byte-equivalent JSON object |
| V18 final-call parity | 0 disagreements / 67 libraries |
| V18 pair-count parity | 0 disagreements / 7,887,540 pairs |
| Single-process throughput | 23,738 pairs/s |
| Peak resident memory | 0.295 GiB |
| Frozen throughput floor | 10,000 pairs/s; pass |
| Frozen memory ceiling | 2 GiB; pass |
| Reproducible wheel | two identical 151,778-byte wheels |
| Wheel SHA-256 | `672a7f8846a220696ef12dfb8d6527404bde60b0e3813b2b6c754131b138c630` |
| Wheel-contained release smoke test | pass |

The full V18 parity pass is important because V18 used leakage-free fold signatures during validation, whereas the deployable database uses the frozen global signatures. After truth reveal, rescanning every anonymous V18 FASTQ with the production database reproduced all final calls exactly. This is an implementation/transport audit, not another blind biological experiment.

![V19 release audit](../results/kmer_sphere_v19_production_release_summary.png)

## Failure behavior and terminology

The API distinguishes three states that operators must preserve:

1. `complete` plus a target call means the branch evidence passed.
2. `complete` plus no calls means no reportable evidence at the declared operating point. It does not exclude a strain below the reporting depth.
3. `abstain_unsupported` means scientific interpretation is disallowed. Calls are suppressed even when `raw_candidate_calls` contains evidence.

The `reporting_target_depth` value is the abundance floor the assay is reporting, not a pre-call estimate of whether the unknown strain is present. This avoids a circular contract for negative samples. It is still operator-declared: V19 validates its range but cannot prove the declaration from FASTQ alone.

Malformed, truncated, empty, corrupt-gzip, read-count-mismatched, identifier-mismatched, mate-swapped, invalid-base, invalid-quality, and same-file R1/R2 inputs fail closed with a structured error. Non-PE150 data are syntactically valid but scientifically unsupported, so they abstain.

## Monitoring and rollback

The CLI aggregates JSONL output into status, unsupported-reason, and per-target call-rate summaries. Default operational alerts are an unsupported fraction above 10% or an absolute target call-rate shift above 20 percentage points from a site-supplied baseline. V18 rates must not be used as that baseline because the validation panel was enriched by design.

The first release has no prior production version. Its rollback target is therefore “no automated call,” with samples quarantined for the reviewed research/manual workflow. Later releases must roll back code, marker database, schema, and thresholds as one inseparable unit. The operator procedure is in `docs/operations/strain-caller-v1-runbook.md`.

## Interpretation and remaining risk

V19 closes the engineering gap between a validated research caller and a deployable release candidate. It does not close the evidence gaps:

- V18 included eight independent HDE04 genomes and sixteen independent outside-neighborhood genomes, but no new independent HDE06 genome was available.
- The perfect V18 point estimates still have wide Wilson intervals (positive lower bound 0.676; negative lower bound 0.806).
- Real HDE06 read controls were previously evaluated genomes and their insert sizes were not independently verified.
- Depth, error, insert, and context declarations remain upstream responsibilities.
- Throughput and memory are measurements on one host, not universal service-level guarantees.

Accordingly, `v1.0.0` should enter controlled deployment with site commissioning, immutable inputs, explicit metadata provenance, call-rate monitoring, and manual review of early positives and all abstentions. Expansion to other read lengths, platforms, contexts, insert distributions, species, or strain neighborhoods requires a new version and independent validation rather than a configuration change.
