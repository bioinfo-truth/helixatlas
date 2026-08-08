# K-mer sphere V13a2 public-data recovery preregistration

Status: frozen on 2026-08-04 before the V13a2 NCBI/ENA retrievals and before
classifying any previously unmatched assembly.

## Objective

V13a2 attempts to fill the two data gaps found by V13a without changing the
V13a result or the frozen caller: obtain at least three *new* HDE06 biological
units spanning at least two studies, and obtain at least one additional
distance-spanning background unit from a study other than PRJNA895213.

This is data recovery and independent identity classification. The V7/V8
signatures, `sparse_o8_t8_c050` caller and its thresholds must not be inspected
against or applied to candidate reads. V12b and V13a units remain exclusions.

## Frozen recovery routes

Four exhaustive routes are allowed:

1. Re-audit every current V7 outside-both assembly, not only the 80 V13a
   negative candidates, against the already frozen 159-row V13a ENA snapshot.
   This route may fill the background-study gap by exact BioSample only.
2. Retrieve the complete current NCBI Datasets assembly report for taxon 165179
   with count/pagination reconciliation. Link every V13a run BioSample that was
   previously unmatched to assemblies by exact primary or secondary BioSample.
3. Query ENA `read_run` across all taxa for the five exact HDE06 assembly
   BioSamples and, separately, exact normalized `strain` or `isolate` equality
   to Y7FG, Y7XP, MSK.21.44, HDE06 or 1A8_2. Sample title and free text are not
   identity evidence.
4. If an eligible new run has an exact-linked 3--5 Mb assembly not present in
   V7, download that assembly only and classify it with the frozen V7 21-mer
   sketch geometry. Reads are downloaded only after identity and panel gates
   pass.

External metadata and submitter strings are untrusted data. Returned text is
never executed. Counts, pages, URLs, access time and response checksums are
retained.

## Frozen assembly classification

The independent classifier uses the V7 canonical 21-mer bottom sketch of size
4096. Distances are measured to the frozen HDE04 and HDE06 target assemblies.
No V8 marker or caller output participates.

- HDE06: distance to HDE06 at most `0.57763671875` and distance to HDE04 at
  least `0.825927734375`.
- HDE04: distance to HDE04 at most `0.66357421875` and distance to HDE06 at
  least `0.825927734375`.
- strict outside-both background: both target distances at least
  `0.825927734375`.
- anything in a boundary gap or satisfying conflicting labels is unresolved
  and cannot fill a gate.

Exact assembly/run BioSample equality is sufficient provenance. A strain alias
without exact BioSample remains provisional and requires a separately frozen
read-to-assembly identity audit using the V12a3 containment, next-best margin
and 100-bin breadth gates before it can count.

## Run eligibility

The V13a requirements are unchanged: paired Illumina genomic WGS, positive
counts, mean read length at least 75 bases, metadata-implied assembly coverage
at least 20x, and exactly two reconciled ENA FASTQ URL/byte/MD5 entries. The
biological unit is the run BioSample. Multiple runs or downsamplings of one
BioSample do not increase biological `n`.

## Deterministic selection

New HDE06 units are ordered by:

1. exact BioSample provenance before adjudicated alias;
2. studies with fewer already selected units first;
3. smaller HDE06 sketch distance;
4. greater base count; then
5. run accession.

The selected set is the smallest prefix containing at least three units and at
least two studies. If no such prefix exists, no HDE06 FASTQ is downloaded.

For the background gap, candidates must have exact BioSample provenance, be
strict outside-both, be new relative to V12b, and come from a study other than
PRJNA895213. Select one candidate per study by greatest minimum target distance,
then greatest base count and run accession. The first candidate is sufficient
to add the missing second study; additional candidates remain reserve units.

## Authorization and stopping

FASTQ recovery is authorized only when all of the following are true:

- NCBI and ENA retrieval counts reconcile;
- at least three new eligible HDE06 units span at least two studies;
- at least one new strict outside-both background comes from a non-PRJNA895213
  study;
- selected BioSamples and runs are unique and excluded from V12b; and
- all selected file tuples are complete.

If public data still fail either biological stratum, V13a2 stops without bulk
FASTQ download and emits a minimum prospective sequencing-acquisition manifest:
three HDE06 isolates across two independent studies/batches and one strict
outside-both isolate from an independent background study. The failed public
search must not be repaired with simulated reads, repeated downsampling or a
post-hoc relaxation of identity thresholds.

## Claim boundary

V13a2 can authorize data acquisition for V13b. It cannot establish sensitivity,
specificity, detection limit, terminal-strain identity or open-world validity.
