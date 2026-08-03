# K-mer sphere v12a empirical-FASTQ metadata availability findings

## Executive conclusion

V12a completed its preregistered metadata-only audit without downloading or
scanning any reads. The NCBI SRA snapshot was complete and internally
reconciled, but the frozen V12b panel gate did **not** pass:

```text
v12b_authorized = false
advance_to_open_world_claim = false
```

The strict search found enough eligible HDE04 data and an exact DSM 18205
background run. It found no eligible HDE06 whole-genome paired Illumina run
and no eligible outside-both control. The correct next action is therefore to
obtain those missing biological units or preregister a scientifically distinct
stress arm. It is not valid to relax `WGS` to `WGA` or `AMPLICON` after seeing
this result and silently treat those records as replacements.

## Frozen retrieval and eligibility

The contract was frozen before the first SRA query. It contained 22 exact
versioned assemblies and 22 BioSamples: all 19 V11 representatives, the unique
nearest-outside assemblies, and the DSM 18205 background.

NCBI SRA ESearch was run on the frozen BioSample set, followed by EFetch of
every returned experiment package. A run was eligible only if it was public,
linked to the exact BioSample, `WGS`, `GENOMIC`, `PAIRED`, `ILLUMINA`, contained
two reads per spot, had a mean inferred read length of at least 75 bases, and
provided at least 20x metadata-implied coverage in one run.

The biological unit is the BioSample. Multiple experiments or runs from one
BioSample do not create additional biological replication.

## Retrieval reconciliation

| Endpoint | Count |
|---|---:|
| Frozen candidate assemblies | 22 |
| Frozen candidate BioSamples | 22 |
| SRA server count | 14 |
| Retrieved SRA UIDs | 14 |
| Parsed experiment packages | 14 |
| Packages matching exact candidate BioSamples | 14 |
| Candidates with any public run | 11 |
| Candidates with an eligible run | 5 |
| Total runs inspected | 14 |
| Eligible runs | 5 |

The server count, retrieved UID count, parsed package count and exact
BioSample mapping all reconciled. No pagination or unmatched-record ambiguity
remains in this snapshot.

The primary source was the NCBI Sequence Read Archive via the documented
E-utilities ESearch and EFetch interfaces, accessed 2026-08-03. The exact
query, UIDs, URL parameters without API credentials, raw responses and
SHA-256 checksums are frozen in the committed artifacts. No NCBI API key was
used, and calls respected the anonymous request limit.

## Eligible empirical runs

| Role | Assembly | BioSample | Run | Instrument | Mean read length | Implied coverage |
|---|---|---|---|---|---:|---:|
| Background | `GCF_025151535.1` | `SAMN20222705` | `SRR15171190` | NovaSeq 6000 | 146 bp | 365.8x |
| HDE04, lowest margin | `GCF_026095215.1` | `SAMN31497795` | `SRR22121255` | MiSeq | 251 bp | 57.7x |
| HDE04 | `GCF_026095235.1` | `SAMN31497793` | `SRR22121258` | MiSeq | 251 bp | 76.6x |
| HDE04, highest eligible margin | `GCF_050314935.1` | `SAMN44795552` | `SRR31382218` | HiSeq 2500 | 151 bp | 257.4x |
| HDE04 | `GCF_052064565.1` | `SAMN48950596` | `SRR33888987` | NextSeq 500 | 147.2 bp | 85.8x |

The deterministic partial V12b panel selected
`GCF_026095215.1` and `GCF_050314935.1`, the lowest- and
highest-margin eligible HDE04 representatives. This is a useful future HDE04
stress pair, but it is not a substitute for the missing HDE06 units.

## Why the full panel stopped

| Frozen gate | Result | Interpretation |
|---|---:|---|
| Two HDE04 BioSamples | pass | Four eligible HDE04 units exist |
| Two HDE06 BioSamples | **fail** | Zero eligible HDE06 units |
| Exact DSM 18205 background | pass | One high-coverage paired Illumina WGS run |
| Outside-both control | **fail** | Public data exist, but strategy is WGA rather than WGS |
| Selected BioSamples unique | pass | No pseudoreplication among available selections |
| SRA counts reconciled | pass | Retrieval was complete for the frozen query |

The most informative excluded records were:

- HDE06 `GCF_019249655.2` / `SRR14522738`: paired Illumina, but
  `AMPLICON`, not whole-genome sequence;
- outside-both `GCF_009494395.1` / `SRR9972959`: paired Illumina
  `WGA`, not the preregistered `WGS` strategy;
- HDE04 `GCF_019249805.2` / `SRR14522739`: `AMPLICON`;
- older HDE04 `GCF_002224675.1` / `SRR5807902`: single-read LS454.

Across all excluded runs, the failure flags were: strategy not WGS in five,
single layout in four, non-Illumina platform in four, and not exactly two reads
per spot in four. One ONT metadata record also lacked a usable inferred mean
read length. A run may carry more than one failure flag.

## Scientific interpretation

V12a does not say that the caller fails on empirical reads; no read was opened
and no call was made. It says that the exact public panel proposed for a
balanced two-neighborhood empirical test does not currently exist under the
frozen data-quality definition.

This distinction matters. Running only the available HDE04 samples and
reporting a successful result as general empirical validation would confound
neighborhood with data availability. Treating multiple runs as replicates
would be pseudoreplication. Treating amplicon data as WGS would test a different
biological question, because absence of markers outside the amplified locus is
structural rather than a caller error.

The available instruments also span MiSeq, HiSeq, NextSeq and NovaSeq. A future
V12b run order should block or stratify by instrument/read length where
possible; instrument must not be allowed to align perfectly with neighborhood.
At present that confounding cannot be removed because HDE06 has no eligible
unit at all.

## Recommended next action

1. **Acquire HDE06 empirical WGS.** Search for newly released exact-BioSample
   runs in a future snapshot or generate paired Illumina-like WGS for at least
   two HDE06 isolates. This is the primary blocker.
2. **Acquire an outside-both WGS control.** Prefer exact
   `GCF_009494395.1`; otherwise define a new metadata-first outside-both
   candidate set in a separate preregistration before inspecting run outcomes.
3. **Retain the partial panel.** The two frozen HDE04 extremes and DSM 18205
   background are ready for use once the missing strata are filled.
4. **Optional WGA stress arm.** `SRR9972959` could test amplification bias,
   but only under a new, explicitly separate WGA preregistration. It must not
   satisfy the failed WGS control gate retroactively.
5. **Sequence-level QC before calling.** When V12b becomes eligible, verify
   read/assembly identity, contamination, pair integrity and achieved coverage
   without changing the caller. Metadata alone cannot establish those facts.

## Artifacts and reproduction

```bash
uv run python kmer_sphere_v12a_metadata_audit.py --freeze-contract
uv run python kmer_sphere_v12a_metadata_audit.py
uv run python kmer_sphere_v12a_metadata_audit.py --from-raw
uv run python -m unittest
```

Committed outputs:

- preregistration: `docs/kmer-sphere-v12a-preregistration.md`;
- frozen contract: `results/kmer_sphere_v12a_contract.json`;
- compressed raw SRA responses: `results/kmer_sphere_v12a_sra_raw.json.gz`;
- normalized audit and partial panel:
  `results/kmer_sphere_v12a_metadata_audit.json`;
- implementation: `kmer_sphere_v12a_metadata_audit.py`; and
- tests: `test_kmer_sphere_v12a_metadata_audit.py`.

Raw metadata may contain untrusted public submitter text. The workflow parses
only declared fields and never executes returned content.
