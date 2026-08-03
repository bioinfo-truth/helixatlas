# K-mer sphere V12b empirical caller validation preregistration

Status: frozen on 2026-08-03 before downloading or inspecting the three new
HDE04/background FASTQ runs and before running the neighborhood caller on any
V12b library.

## Question and decision boundary

V12b asks whether the already locked local-neighborhood caller detects four
empirical strain libraries at low abundance while remaining silent on an exact
DSM 18205 background and an independently audited outside-both isolate. It is
a closed-panel validation of two predefined neighborhoods. It cannot establish
terminal-strain identity, exhaustive taxonomic specificity, or open-world
absence.

The v7/v8 signatures, anchor-to-island assignments and the V8b
`sparse_o8_t8_c050` thresholds are immutable. The production path is the
numeric canonical-k-mer scanner; the V11 Aho--Corasick exact-string matcher is
the independent oracle. V12b may make the production scanner aware of variable
read lengths, but may not change marker matching, per-pair/per-anchor counting,
the two-island support requirement, evidence metrics, or caller thresholds.

## Frozen biological panel

The six biological units were chosen before V12b outcomes from the V12a and
V12a3 artifacts:

- HDE04 low-margin exact BioSample: `GCF_026095215.1`, strain F3-7,
  `SAMN31497795`, run `SRR22121255`;
- HDE04 high-margin exact BioSample: `GCF_050314935.1`, strain SGI.055,
  `SAMN44795552`, run `SRR31382218`;
- HDE06 strain-alias unit Y7FG: `GCF_016803185.1`, assembly BioSample
  `SAMN12329126`, run BioSample `SAMN12328921`, run `SRR9729124`;
- HDE06 strain-alias unit Y7XP: `GCF_016803255.1`, assembly BioSample
  `SAMN12329125`, run BioSample `SAMN12328920`, run `SRR9729120`;
- exact DSM 18205 background: `GCF_025151535.1`, `SAMN20222705`, run
  `SRR15171190`; and
- exact outside-both isolate: `GCF_026015505.1`, strain Ind63-37,
  `SAMN31497810`, run `SRR22121293`.

The HDE06 aliases and outside-both run already passed V12a3 FASTQ integrity,
paired-read, assembly-identity, identity-margin and 100-bin breadth gates. The
three remaining exact-BioSample runs must be retrieved from ENA by exact run
accession. Their file paths, byte counts and MD5 values are frozen before
download. Every downloaded file must match both byte count and MD5; every pair
stream must reconcile to the ENA spot count with no mate-name or FASTQ-format
error.

## Frozen library construction

Seed `20260809` controls all sampling and order. Coverage is defined as raw
paired sequence bases divided by the linked assembly length. Pair counts are
fixed before materialization as
`round(requested_coverage * assembly_length / ENA_mean_pair_bases)`, where
`ENA_mean_pair_bases = base_count / spot_count`. Sampling is without replacement
from zero-based source-pair indices.

For each positive biological unit, target reads are sampled at 1.0x, 0.5x and
exploratory 0.25x. Independently sampled DSM reads contribute 9.0x, 9.5x and
9.75x respectively. Each unit/depth combination has three seeded technical
replicates; these are not biological replicates. DSM-only and outside-both
controls are each sampled once at 10x. This produces 38 materialized paired
FASTQ libraries.

The nine `(coverage, technical replicate)` positive blocks occur in a seeded
order. Every block contains both HDE04 and both HDE06 units in a separately
seeded within-block order. The two negative controls are inserted at seeded
block boundaries. This prevents neighborhood identity from being ordered as a
single batch; instrument and study remain recorded provenance variables rather
than randomized factors.

Materialized records retain source run and zero-based source-pair index in the
header. Each component records its frozen selected indices, index SHA256,
expected pair count and expected source-base total. Each library records
paired FASTQ SHA256, parsed pair count, component pair/base totals and achieved
coverage. Materialization is valid only if all quantities reconcile.

## Frozen caller and evidence audit

Both scanners operate on every materialized library. A marker is counted at
most once for a pair/anchor and only if at least two marker islands of that
anchor occur across the pair. For each neighborhood the frozen evidence fields
are occupied anchors, repeated-support anchors, total phased fragments, maximum
single-anchor fraction, effective anchor count, occupied-anchor bandwidth CV
and median occupied-anchor support.

For every missing expected call, the report attributes failure to one or more
unchanged caller conditions: fewer than eight occupied anchors, fewer than
eight phased fragments, missing concentration, or concentration above 0.50.
Unexpected calls are attributed with their evidence metrics and supporting
anchor counts. Breadth summaries are reported by biological unit and depth;
technical replicates are never treated as independent biological samples.

## Frozen advance gates

All of the following must pass to authorize a next closed-panel stage:

1. all six source run/file provenance and integrity records reconcile;
2. all 38 libraries reconcile selected, written and parsed pair/base totals and
   paired FASTQ checksums;
3. numeric scanner and independent string oracle anchor-count vectors, evidence
   metrics and calls agree exactly for all 38 libraries;
4. every biological unit calls its expected neighborhood in all three 1.0x
   technical replicates;
5. every biological unit calls its expected neighborhood in at least two of
   three 0.5x technical replicates; and
6. there are zero absent-label calls: the opposite neighborhood in every
   positive library at every depth and either neighborhood in both controls.

The 0.25x expected-label sensitivity is descriptive and non-gating. A gate
failure is retained and explained; signatures, caller thresholds, units,
depths, or replicates are not altered after outcome inspection. Even complete
success sets `advance_to_next_closed_panel_stage=true` and
`advance_to_open_world_claim=false`.

## Required outputs

- frozen panel and ENA response snapshot with checksums and access date;
- deterministic selected-index manifests and materialized FASTQ checksums;
- per-library production/oracle counts, calls, breadth and failure attribution;
- aggregate sensitivity/specificity gate table and figures;
- automated tests for panel composition, variable-read numeric equivalence,
  deterministic sampling, caller attribution and decision logic; and
- a detailed findings report with limitations and next-step recommendations.
