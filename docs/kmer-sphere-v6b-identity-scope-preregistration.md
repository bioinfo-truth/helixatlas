# K-mer sphere v6b nearest-neighbor identity-scope preregistration

Status: frozen on 2026-08-02 after a metadata-only NCBI catalog audit and
before downloading or scanning any catalog-delta sequence.

## Question and decision

V6 found many local identity anchors, but it tested HDE04 and HDE06 rather
than their actual nearest panel neighbors. V6b asks the narrower question:

> Against HDE06--1A8_2 and HDE04--Ncuspy 516, is the finest reproducible
> identity unit each terminal assembly edge, or only the nearest-pair clade?

This is an identity-scope audit, not a read caller or a claim that a strain is
globally unique. The outcome for each nearest pair is exactly one of
`terminal`, `pair_clade`, or `unresolved`. A later read experiment may use only
the scope that passes here.

## Independent units and frozen focal pairs

Assemblies from distinct BioSamples are the independent biological units.
K-mers, islands, and windows are nested measurements and are not replicates.
The two pairs were selected from the already completed v6 guide-distance
audit, before v6b marker construction:

- HDE06 (`GCF_019249655.2`) and 1A8_2 (`GCF_051861805.1`);
- HDE04 (`GCF_019249805.2`) and Ncuspy 516 (`GCF_054890165.1`).

These pairs are operational nearest-neighbor edges in the v6 21-mer sketch
guide tree. They are not asserted to be clades in a recombination-aware
species phylogeny.

## Frozen reference and open-set panels

The 129 assemblies already frozen in v6 are the reference panel. Because
their sequences were inspected in v6, they may define candidate markers but
cannot provide new external confirmation.

Before any new FASTA was downloaded or scanned, the official NCBI Datasets
genome report API for *Segatella copri* taxid 165179 returned 1,156 assembly
reports. After retaining current RefSeq GCF accessions and 3--5 Mb assemblies,
292 assemblies remained. Relative to the v6 reference panel:

- five catalog-delta assemblies also met the v6 limit of at most 100 contigs;
- 157 catalog-delta assemblies had 101--500 contigs;
- one assembly had more than 500 contigs and is excluded.

The five higher-quality assemblies form the external catalog-delta challenge:

- `GCF_052349145.1`, `GCF_052350985.1`, `GCF_052356565.1`, and
  `GCF_052370395.1`, submitted by NFDI4Microbiota;
- `GCF_964244035.1`, submitted by Monash University.

Neither submitter occurs in the v6 panel. Release dates predate v6, so this is
a prospectively unopened catalog delta, not a temporal validation cohort.
The 157 fragmented assemblies form a presence-only adversarial panel: finding
a candidate marker in one invalidates that marker, but failure to find it does
not support uniqueness because assembly incompleteness can cause false
absence. Exact metadata, API query, panel membership, and later FASTA SHA256
values are recorded in the frozen v6b panel artifact.

## Operational terminal and pair-clade edges

A canonical 31-mer is a reference-panel terminal marker for focal assembly
`T` when it occurs exactly once in `T` and is absent from all other 128 v6
assemblies, including `T`'s paired nearest neighbor.

A canonical 31-mer is a reference-panel pair-clade marker for pair `(A, B)`
when it occurs exactly once in both `A` and `B` and is absent from every other
v6 assembly. This operational pair-clade marker identifies the pair jointly;
it does not distinguish `A` from `B`.

A marker survives catalog-delta challenge when it is absent from all five
higher-quality challenge assemblies. It survives the expanded audit when it
is additionally absent from all 157 presence-only adversarial assemblies.
Reverse complements are equivalent, and ambiguous sequence creates no marker.

## Local anchors and mechanistic redundancy

Overlapping marker 31-mers are merged into one island so one substitution or
short edit is not counted up to 31 times. An island is usable only when it
contains at least three exact marker 31-mers. A 150 bp anchor requires:

- at least two non-overlapping usable marker islands;
- at least 20 bp between the first and last island starts;
- at least 60 bp from the first island start to the last island end; and
- at least 10 kb between selected anchor centers on the same contig.

Thus two locally phased events remain the mechanistic minimum supported by
v5, while three markers per island and multiple widely separated loci supply
error and genomic redundancy. V6's post hoc-inappropriate three-island rule is
not reused.

For HDE04 and HDE06, anchors within 10 kb of any v1--v5 truth window remain
excluded. Their nearest-neighbor assemblies have no prior-study coordinates,
so no coordinate exclusion is applicable. Pair-clade anchors are evaluated
separately on both pair members.

## Frozen gates and scope selection

For each focal member and each applicable edge type, reference-panel anchors
are selected before either new panel is opened. An edge-member passes only if:

1. at least 12 selected anchors survive the full expanded audit;
2. at least 80% of its reference-panel selected anchors survive;
3. every surviving anchor retains at least two islands with at least three
   exact markers per island and satisfies the frozen spacing rules;
4. no selected anchor overlaps an applicable prior-study mask; and
5. every retained marker satisfies the exact copy and panel rules.

For each nearest pair:

1. choose `terminal` only if both members' terminal edges pass;
2. otherwise choose `pair_clade` only if pair-clade anchors pass on both
   members;
3. otherwise choose `unresolved`.

No threshold or panel membership may change after catalog-delta sequence is
opened. V6b advances to a separately preregistered read-level experiment only
if neither pair is unresolved, and any reported label must use the selected
scope. Catalog-delta and fragmented-panel effects are also reported
separately so the conservative presence-only screen is auditable.

## Required artifacts

- frozen v6b panel metadata, membership classes, API provenance, and FASTA
  checksums;
- per-edge candidate, reference-unique, challenge-surviving, and expanded-
  surviving marker counts;
- complete island and selected-anchor tables for both members of each pair;
- machine-readable gates, pair scope decisions, and resource measurements;
- tests for panel freezing, terminal and pair-clade marker logic, marker-
  island redundancy, asymmetric pair failure, and artifact integrity;
- a findings report distinguishing finite-panel scope selection from global
  strain validation.
