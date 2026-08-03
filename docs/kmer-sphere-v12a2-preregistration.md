# K-mer sphere v12a2 empirical-data recovery preregistration

Status: frozen on 2026-08-03 before querying ENA run outcomes for the V12a2
candidate set. Amended before opening those outcomes after the ENA schema
probe described below.

## Pre-outcome ENA field-semantics amendment

The initial contract used `secondary_sample_accession` for BioSample because
the ENA field description calls it the secondary sample accession. A schema
probe against the already known V12a run `SRR14522738` showed that ENA exposes
its NCBI BioSample as `sample_accession=SAMN19158400` and its SRA sample as
`secondary_sample_accession=SRS8962438`. The initial count query therefore
returned zero before any candidate run outcomes were opened and wrote no raw
or audit result.

Contract schema v2 corrects only the exact-match/query field to
`sample_accession`. Candidate BioSamples, ordering, eligibility, gates and
required counts are unchanged. The probe run was already present in the V12a
result, so this amendment introduces no new outcome information.

## Purpose

V12a found no eligible HDE06 paired-Illumina WGS BioSample and no eligible
outside-both WGS control. V12a2 attempts to recover those two missing strata
without changing the neighborhood definitions or retrospectively treating
amplicon/WGA records as WGS.

This remains a metadata-only stage. It may freeze direct FASTQ URLs and
checksums, but it must not download or scan reads unless the complete recovery
gate passes.

## HDE06 recovery stratum

HDE06 positives are restricted to the five frozen v7 members. Similar genomes
outside that five-member neighborhood cannot become positives merely because
public reads are available. Their exact assembly BioSamples are queried through
the ENA `sample_accession` field as an independent INSDC metadata
cross-check of the NCBI SRA result.

At least two distinct eligible HDE06 BioSamples are required. Multiple runs or
experiments from one BioSample do not increase biological n.

## Outside-both recovery stratum

Candidate controls are chosen before opening ENA outcomes. Starting from the
279 current-eligible RefSeq assemblies frozen by V10, the procedure excludes:

- all HDE04 and HDE06 members;
- every assembly already audited in V12a; and
- duplicate BioSamples.

For each remaining assembly, its frozen v7 sketch distance to HDE04 and HDE06
is retrieved from the two ranking tables. Candidates are ordered by minimum
distance to either neighborhood, then maximum distance, then accession. The
first 20 unique BioSamples form the immutable outside-both recovery set. This
selects difficult near-boundary negatives without inspecting read metadata.

The first eligible candidate in that same order becomes the control. Metadata
availability must not change its order.

## ENA retrieval and frozen eligibility

The ENA Portal API is queried exhaustively by exact secondary BioSample
accession through ENA's `sample_accession` field for NCBI-origin records.
Count and search responses, query parameters, field list, access
date and SHA-256 checksums are retained. External metadata is untrusted data
and is never executed.

A run is eligible only when all conditions hold:

- exact candidate BioSample;
- `WGS`, `GENOMIC`, `PAIRED`, `ILLUMINA`;
- positive read and base counts;
- inferred mean read length at least 75 bases;
- at least 20x metadata-implied coverage in one run; and
- at least two FASTQ file URLs with aligned byte-count and MD5 entries.

ENA reports `read_count` as spots for these paired-run rows. The per-end mean
read length is therefore computed as `base_count / (2 * read_count)`. This
metadata-field interpretation was corrected before any V12a3 sequence was
inspected; it changes no candidate, eligibility result or threshold.

The largest eligible run per BioSample is retained, with run accession as the
tie-break. The V12a criteria are not relaxed.

## Recovery and download gate

Read download is authorized only if:

- ENA server and retrieved counts reconcile;
- every returned row maps to the frozen candidate BioSamples;
- at least two distinct HDE06 BioSamples have eligible runs;
- at least one frozen outside-both candidate has an eligible run; and
- all selected BioSamples are distinct.

If the gate fails, no read is downloaded. Instead V12a2 produces a sequencing
or data-contribution specification for the missing HDE06 units and retains any
eligible outside-both run for a future complete panel.

## Prospective acquisition specification

If public HDE06 data remain absent, the preferred biological extremes are
chosen from already observed V11 evidence: the lowest-occupancy and
highest-occupancy HDE06 members with distinct BioSamples. Requested data are
paired Illumina 2x150 WGS, preferably PCR-free, at at least 30x raw coverage,
with a 300--500 bp insert target, no WGA or targeted amplification, and an
explicit BioSample/isolate link. These requirements describe new data
generation; they do not alter the 20x public-run metadata eligibility gate.

## Decision scope

V12a2 can authorize download and sequence-level QC for V12b. It cannot
authorize caller validation, terminal-strain identification or an open-world
claim.
