# K-mer sphere v12a empirical-FASTQ metadata audit preregistration

Status: frozen on 2026-08-03 before issuing any V12a SRA metadata query.

## Question and scope

V12a asks whether enough public isolate-read data exist to run a small,
interpretable V12b empirical FASTQ validation of the frozen neighborhood
caller. It is an availability audit, not a caller evaluation.

V12a may retrieve assembly, BioSample, experiment and run metadata. It must not
download reads, inspect sequence or quality values, run either anchor scanner,
or change v7/v8 signatures and the v8b `sparse_o8_t8_c050` rule. A negative
availability result is retained as a valid stop decision rather than being
repaired by relaxing criteria after inspection.

## Retrieval contract

The candidate universe is fixed from committed artifacts:

- all 19 V11 low-abundance representatives;
- the unique V11 nearest-outside assemblies;
- the DSM 18205 background assembly `GCF_025151535.1`.

Each exact versioned assembly accession is mapped to its already frozen
BioSample in `results/kmer_sphere_v7_neighborhood_panel.json`. NCBI SRA is
searched exhaustively for those BioSample accessions with ESearch, followed by
batched EFetch of every returned public experiment package. The query count,
retrieved UID count, parsed package count, unmatched packages, access date,
endpoint parameters and response checksums must be recorded.

External submitter metadata is treated as untrusted data and is parsed only
into declared fields. No returned value is executed or interpolated into a
shell command.

## Frozen run eligibility

A run is eligible only when all of the following metadata conditions hold:

- exact candidate BioSample accession;
- library strategy `WGS`;
- library source `GENOMIC`;
- library layout `PAIRED`;
- platform `ILLUMINA`;
- exactly two reads per spot;
- positive spot and base counts;
- inferred mean read length at least 75 bases; and
- a single run provides at least 20x metadata-implied coverage of the linked
  frozen assembly.

The largest eligible run per BioSample is selected, breaking ties by run
accession. Runs from one BioSample are not biological replicates and are never
used to inflate sample size.

## Deterministic V12b panel selection

For each neighborhood, eligible V11 representatives are ranked using only
already observed V11 evidence, not SRA sequence outcomes. The first selected
unit is the lowest-margin eligible representative by occupied anchors, phased
mass, effective anchors and accession. The second is the highest-margin
eligible representative by the reverse order, with a distinct BioSample.

V12b is authorized only if all conditions are met:

- two distinct eligible HDE04 BioSamples;
- two distinct eligible HDE06 BioSamples;
- an eligible exact DSM 18205 background BioSample;
- an eligible outside-both `GCF_009494395.1` BioSample;
- all six selected biological units are distinct; and
- the SRA server count, retrieved UID count and parsed package count reconcile.

Failure of any condition stops V12b. A missing category may be filled only by
a new preregistration and a new metadata snapshot, not by post hoc substitution.

## Frozen V12b design if authorized

The four positive BioSamples will each be downsampled at target coverages 1.0x,
0.5x and exploratory 0.25x. Real DSM 18205 reads will fill the remainder to
10x total coverage. Three seeded downsampling replicates per biological unit
and coverage quantify sampling variability; they remain technical replicates
and do not change biological n.

The exact background and outside-both samples will each be run at 10x. The
opposite-neighborhood positives are also absent-label controls. Processing
order will be seeded and blocked so neighborhood, coverage and controls are
distributed across run order rather than confounded with it.

The v7/v8 signatures, `sparse_o8_t8_c050` thresholds and V11 independent
string oracle remain frozen. V12b primary gates are:

- every selected BioSample calls its expected label in all three 1.0x
  technical replicates;
- every selected BioSample calls its expected label in at least two of three
  0.5x technical replicates;
- zero absent-label calls across positives and both negative controls;
- exact numeric-versus-independent-oracle anchor counts and calls; and
- parsed/materialized pair totals and checksums reconcile.

The 0.25x arm estimates the failure surface and is not an advance gate. V12b
still cannot authorize a terminal-strain or open-world claim.

## Required V12a outputs

- a machine-readable frozen retrieval contract;
- normalized per-run and per-BioSample eligibility records;
- compressed raw ESearch/EFetch responses with checksums;
- count reconciliation and explicit stop/advance decision;
- the deterministically selected V12b panel when available; and
- a report distinguishing run, experiment and BioSample replication levels.
