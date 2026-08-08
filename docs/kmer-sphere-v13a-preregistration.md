# K-mer sphere V13a external empirical panel preregistration

Status: frozen on 2026-08-04 before issuing the V13a ENA data query.

## Question and scope

V13a asks whether enough *new* public isolate-read data exist for an external
V13b specificity/titration experiment, and freezes how local branch-band shape
will be described. It is a metadata and design audit. It must not download new
reads, scan sequence, run the caller, or change the V7/V8 signatures or the
V8b `sparse_o8_t8_c050` rule.

V12b remains an external result and cannot become V13 development data. Its
four positive BioSamples/runs, DSM background and outside-both control may be
used as sentinels, but do not count toward V13's new biological replication.

## Frozen candidate universe

The assembly universe is the intersection of the V7 classified 292-assembly
panel and the latest frozen V10 RefSeq catalog snapshot. Positive candidates
are all current V7 HDE04 and HDE06 neighborhood members. Negative candidates
are current assemblies outside both neighborhoods with distinct BioSamples:

- the 40 smallest minimum HDE04/HDE06 sketch distances form the near-boundary
  stratum; and
- 40 deterministically spaced ranks across the remaining distance distribution
  form the distance-spanning background stratum.

Candidates are fixed before ENA outcomes. Assembly accession, BioSample,
strain, genome size, submitter, neighborhood distances and candidate stratum
are retained. V12b run and run-BioSample identifiers are frozen exclusions from
the count of new biological units.

## Retrieval contract

ENA Portal `read_run` is queried exhaustively for NCBI taxon 165179 with the
server-side filters `WGS`, `GENOMIC`, `PAIRED` and `ILLUMINA`. A count query
precedes a single complete result query. Returned fields include run,
experiment, sample, study, taxon, instrument, library, read/base count, FASTQ
URLs/bytes/MD5, publication date, strain, isolate, sample alias/title and
collection metadata. Count, rows, URLs, access time and response checksums must
reconcile and be frozen as raw untrusted public metadata.

Exact linkage requires `sample_accession` equality to the frozen assembly
BioSample. A provisional positive strain alias is considered only when exact
linkage is absent and a normalized non-empty ENA `strain` or `isolate` value is
exactly equal to one and only one frozen target strain. Normalization is Unicode
NFKC, case-folding and removal of non-alphanumeric characters. Substrings,
sample titles and free-text descriptions never establish eligibility. Outside
and background candidates require exact BioSample linkage; aliases are not
allowed.

## Frozen run eligibility and selection

A run must have positive read/base counts, exactly two aligned FASTQ URL/byte/
MD5 entries, mean read length at least 75 bases and metadata-implied coverage
of the linked assembly at least 20x. Server-side library/platform filters are
rechecked locally. URLs must point to ENA's FASTQ host and file names must match
the run and mate. One run is retained per run BioSample: greatest base count,
then run accession. One biological unit cannot fill multiple panel roles.

Provisional aliases do not authorize V13b. They authorize a separately frozen
sequence-identity audit requiring exact file integrity, pair reconciliation,
unique-best assembly identity, at least 0.80 target 21-mer containment, at
least 0.02 margin over the next assembly and at least 95/100 target bins.

## V13b availability gates

V13b is authorized only if all conditions hold before sequence inspection:

- at least three new eligible biological units for each of HDE04 and HDE06;
- each positive label spans at least two independent studies;
- provisional aliases, if needed, have completed the independent identity
  audit rather than merely matching submitter text;
- at least four new exact-BioSample near-boundary negative units;
- at least three new exact-BioSample distance-spanning background units from
  at least two studies;
- all selected new biological units are distinct from each other and V12b; and
- ENA count/retrieval and every URL/byte/MD5 tuple reconcile.

A failure remains a valid availability result; no stratum or threshold is
relaxed after inspection.

## Frozen V13b design if authorized

The independent experimental unit is the target isolate BioSample. Technical
downsampling is not biological replication. Each target isolate is tested at
1.0x, 0.5x, 0.25x and 0.125x against each of three distinct empirical
background BioSamples, giving a target-by-depth-by-background factorial. A
seeded blocked order distributes target label, target unit, depth, study,
instrument and background across processing order. Each background and each
near-boundary isolate is also tested alone at 10x.

Primary confirmatory endpoints retain the unchanged caller and V11 exact-string
oracle. A future V13b preregistration must specify sensitivity and specificity
gates before FASTQ download; V13a does not infer a detection limit from metadata.

## Frozen non-tuning branch-band diagnostics

Band diagnostics are secondary and cannot change calls or thresholds. Exact
marker matches are projected to each frozen 150-bp anchor's existing marker
coordinates. Required fields are:

- marker-coordinate coverage: fraction of available marker positions supported;
- island coverage: supported marker islands divided by available islands;
- longest internal unsupported marker-coordinate gap divided by the marker span;
- entrance/core/exit density, using anchor-coordinate thirds `[0,50)`,
  `[50,100)` and `[100,150)`, normalized by available marker positions; and
- entrance-to-exit log density ratio plus minimum-to-maximum third density.

These quantities describe within-anchor path continuity. Across-anchor breadth,
phased mass, effective anchor count, maximum concentration and occupied-anchor
CV remain separate metrics. In particular, CV=0 among singly supported occupied
anchors must not be interpreted as complete band coverage.

## Required outputs

- machine-readable frozen contract and candidate universe;
- compressed raw ENA responses with endpoint/checksum provenance;
- exact and provisional-alias linkage records with filter reconciliation;
- explicit V13b/identity-audit authorization decisions;
- tests for candidate selection, normalization, run eligibility and gates; and
- findings documenting replication level, available strata and claim boundary.
