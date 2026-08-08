# HelixAtlas strain caller v1 operator runbook

Release: `strain-caller-v1.0.0`  
Scientific scope: HDE04/HDE06 neighborhood calls from paired-end 150 bp reads  
Issue: [#7](https://github.com/bioinfo-truth/helixatlas/issues/7)

## Install and verify

Build or install the wheel from the exact release tag. Before accepting work, run:

```bash
helixatlas-strain-caller version
helixatlas-strain-caller validate-release
```

The expected version is `1.0.0`. Validation must report `valid: true`, 249 anchors, 10,553 markers, and marker database SHA-256 `f31859d5ac5e4d586b5586a20d4cb3b516505b9907348f544f02350cfcff6907`. A mismatch is a deployment failure; do not bypass it.

## Call a sample

```bash
helixatlas-strain-caller call \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --reporting-target-depth 0.5 \
  --estimated-substitution-error 0.002 \
  --estimated-insert-size 350 \
  --context outside_background \
  --output sample.calls.json
```

`--reporting-target-depth` is the abundance floor being assayed; it is not an estimate of the unknown strain's actual abundance. The caller does not infer depth, error rate, insert size, or ecological context. Preserve the upstream calculation or laboratory source for those declarations alongside the result.

The output meanings are:

- `complete` with a nonempty `calls` list: the frozen evidence rule called the listed neighborhood(s).
- `complete` with an empty `calls` list: no reportable evidence was seen at the declared operating point. It does not exclude presence below the reporting floor.
- `abstain_unsupported`: one or more operating fields are missing or outside V17. `calls` is deliberately suppressed and the result must not be converted into a negative.
- Exit code 2 with a JSON error on stderr: the input or frozen release failed validation. No scientific result exists.

Store the result JSON unmodified. It contains input hashes, pair count, observed read lengths, declared metadata, evidence metrics, nonzero anchor counts, release version, and caller identity.

## Batch monitoring

Write one caller result per line to a JSONL stream and run:

```bash
helixatlas-strain-caller monitor \
  --input results.jsonl \
  --baseline site-baseline.json \
  --output monitoring-summary.json
```

Create the site baseline only after a representative, reviewed commissioning window. Do not use the V18 panel call rates: it was intentionally enriched for positives and negatives. Monitor at least:

- unsupported fraction and each unsupported reason;
- malformed-input failures outside the result stream;
- call rate by target, site, library protocol, context, insert size, error estimate, reporting floor, and caller version;
- read-length, pair-count, runtime, and memory distributions;
- marker/spec checksum validation at every worker start.

The bundled default alerts when unsupported results exceed 10% or a target's absolute call-rate shift from the supplied baseline exceeds 20 percentage points. These are operational triage limits, not scientific retuning rules.

## Alert response

1. Stop promotion of the affected batch and preserve inputs, declarations, logs, and result hashes.
2. Separate input-format failures, unsupported-envelope changes, checksum failures, resource regression, and biological call-rate drift.
3. Re-run `validate-release`; compare the deployed tag, wheel hash, marker hash, and output schema.
4. Re-run the positive and negative fixtures from `tests/fixtures/v19` on the affected worker.
5. If artifacts and fixtures pass, audit upstream FASTQ production and declared metadata before considering a biological shift.
6. Never change marker content, thresholds, or the envelope as an incident workaround. Such a change requires a new version and independent validation.

## Rollback

The first production release has no prior production caller. Its safe rollback target is “no automated call”: quarantine queued samples and restore the reviewed manual/research workflow. For later releases, retain the previous signed/approved wheel and its marker database as one inseparable unit.

To roll back:

1. Pause new jobs and record the affected release and batch IDs.
2. Redeploy the complete previous tag; never mix caller code, marker database, schema, or thresholds across versions.
3. Run `version`, `validate-release`, both frozen fixtures, and one archived site sample.
4. Replay affected samples from immutable FASTQ and compare input hashes.
5. Mark superseded outputs; do not overwrite them. Preserve both result versions and the rollback incident record.
6. Resume only after the operator and scientific owner approve the reconciliation.

## Capacity and security notes

The scanner is batch-bounded in memory but processes the full decompressed stream. Enforce per-job compressed/decompressed size, wall-time, CPU, and disk quotas in the scheduler. Stage files immutably, verify transfer checksums, and never interpolate sample names into shell commands. The V19 benchmark is a host-specific floor, not a universal service-level guarantee.
