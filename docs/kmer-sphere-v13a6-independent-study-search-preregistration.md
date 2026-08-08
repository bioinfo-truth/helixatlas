# K-mer sphere V13a6 independent-study HDE06 search preregistration

Status: frozen on 2026-08-05 before the V13a6 ENA, NCBI SRA or refreshed NCBI
assembly queries.

## Question and experimental unit

V13a6 asks whether public INSDC data contain at least one additional HDE06
biological isolate BioSample from a study other than PRJNA217052. The study is
the replication block; multiple runs or BioSamples from PRJNA217052 do not
close the independent-study gate.

The search is exhaustive over the frozen query definitions below. It addresses
a known V13a limitation: the original ENA query used exact `tax_id=165179` and
therefore did not explicitly enumerate taxonomic descendants, historical
`Prevotella copri` naming, or NCBI-SRA-only metadata differences.

## Frozen retrieval routes

1. ENA Portal `read_run` count and complete retrieval for
   `tax_tree(165179)` with paired Illumina genomic WGS filters.
2. ENA Portal name queries for `Segatella copri` and `Prevotella copri` with
   the same sequencing filters. These are a coverage cross-check, not an
   additional biological stratum.
3. NCBI SRA ESearch count and complete EFetch for
   `txid165179[Organism:exp]`, plus exact current and historical organism-name
   queries, with WGS, GENOMIC, PAIRED and ILLUMINA filters.
4. A refreshed NCBI Datasets assembly report for taxon 165179, with complete
   pagination and count reconciliation, used only to resolve exact BioSample
   run-to-assembly links.

All server results are retained before local filtering. Counts must reconcile
within each route. External submitter text is treated as untrusted metadata.

## Frozen exclusions and local eligibility

Exclude the five frozen V7 HDE06 BioSamples, the three V13a5 recovered
BioSamples, all runs already present in the 159-row V13a snapshot, and all
BioSamples from PRJNA217052 from satisfying the final study gate. The latter
are still retrieved and counted.

A sequence candidate must be a distinct BioSample with paired Illumina genomic
WGS, two reconciled FASTQ files, mean read length at least 75 bp, and at least
20x metadata-implied coverage using its linked 3--5 Mb assembly size or a
conservative 5 Mb denominator when no usable assembly is linked.

## Frozen identity cascade

1. If a candidate BioSample has a 3--5 Mb assembly, classify that assembly with
   the unchanged V7 canonical 21-mer bottom sketch and boundaries.
2. Otherwise screen the first 50,000 synchronized read pairs against all frozen
   V7 genome sketches. A high-priority de novo candidate requires the global
   best reference to be HDE06, HDE06 sketch coverage at least 0.40, and a margin
   over the best non-HDE06 reference of at least 0.20. These thresholds are
   frozen from the three confirmed V13a5 units before V13a6 data inspection.
3. A read-screen candidate is not an HDE06 BioSample until complete FASTQs pass
   byte/MD5/pair checks, a de novo assembly passes the V13a5 quality gates, and
   that assembly meets the frozen HDE06 distance boundary.

V8 markers, the locked caller and branch-band diagnostics are prohibited from
retrieval, ranking or identity decisions.

## Decision

One new qualifying HDE06 BioSample from a non-PRJNA217052 study closes the
remaining study-replication availability gate and authorizes freezing V13b.
Failure leaves V13b blocked; thresholds and the meaning of an independent study
will not be relaxed after inspection. No terminal-strain or open-world claim is
authorized by this search.
