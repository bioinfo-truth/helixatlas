# K-mer sphere v6 identity-anchor feasibility preregistration

Status: frozen after a metadata-only panel audit and before any v6 anchor
presence scan or result inspection.

## Question and decision

V5 showed that multi-event fragment phase contains information, but also that
real repeats, copied sequence, and structured error can carry phase. V6 first
asks a coordinate-level feasibility question before another read caller is
built:

> Do HDE04 and HDE06 contain enough independent, copy-aware local paths that
> identify their terminal genomic-distance edge against a broad close-strain
> panel and remain unique in genomes withheld by source cohort?

This audit does not estimate read-level sensitivity. It determines whether a
finite-panel identity target exists. A pass advances to a separately frozen
read experiment; a failure stops caller development for strain-level identity
and limits future reports to a coarser identifiable clade.

## Independent units and source snapshot

The independent biological units are assemblies from distinct BioSamples, not
k-mers or windows. Marker k-mers and local windows are nested measurements.

- Source: current NCBI RefSeq bacterial assembly summary retrieved with
  `ncbi-genome-download` 0.3.3.
- Taxon: *Segatella copri*, NCBI species taxid 165179.
- Eligible assembly: live/latest, 3,000,000--5,000,000 bp, at most 100
  contigs, and a non-empty RefSeq FTP path.
- Targets: HDE06 (`GCF_019249655.2`) and HDE04
  (`GCF_019249805.2`).
- Duplicate assemblies remain competitors but are not counted as independent
  support for an edge.

The metadata-only audit found 129 eligible assemblies. This count and the
selection rule are frozen before sequence-level marker analysis. Exact
accessions, metadata, FASTA SHA256 values, and the source-summary SHA256 are
written to the frozen panel artifact.

## Cohort-isolated discovery and challenge panels

RefSeq's generic annotation BioProject is not a useful source cohort, so the
assembly submitter is the blocking variable. Every submitter group is assigned
as a unit; no submitter may occur in both panels.

- The target submitter, Helmholtz Centre for Infection Research - HZI, is
  forced into discovery so HDE04/HDE06 are evaluated against their available
  same-cohort close strains.
- Every other submitter is assigned to challenge when the first 64 bits of
  `SHA256("20260801:" + submitter)` divided by `2^64` are below 0.25;
  otherwise it is assigned to discovery.
- Challenge genomes are invisible when discovery-unique markers are defined.
  They are opened only to estimate finite-panel optimism.

This is a blocked external-challenge design. Windows from one genome are not
treated as independent challenge genomes.

## Guide tree and operational edges

Each assembly is represented by the 4,096 smallest distinct canonical 21-mer
hashes. Pairwise sketch overlap defines an approximate Jaccard distance and a
deterministic neighbor-joining guide tree. The tree is an operational genomic
distance tree, not a recombination-aware species phylogeny.

The primary identity target is each target's terminal edge. Nearest neighbors
and their sketch distances are reported to expose panel difficulty. Internal
edge marker patterns may be summarized exploratorily, but they cannot replace
the frozen terminal-edge endpoint.

## Copy-aware terminal-edge markers

A canonical 31-mer is a discovery terminal-edge marker for a target only when:

1. it occurs exactly once in the complete target assembly;
2. it is absent from every non-target discovery assembly;
3. its target coordinate lies outside a 10 kb exclusion around every v1--v5
   HDE04/HDE06 truth window.

After the discovery marker set is frozen, a marker survives external challenge
only if it is also absent from every challenge assembly. Exact reverse
complements are treated as the same marker. Ambiguous sequence does not produce
a marker.

## Local path anchors and independence

Overlapping marker 31-mers are merged into marker islands so that one SNP or
one short edit cannot masquerade as many independent events. A 150 bp target
window is an eligible identity anchor when it contains:

- at least two non-overlapping surviving marker islands;
- at least 20 bp between the starts of the first and last islands;
- at least 60 bp total marker span;
- no excluded prior-study coordinate.

For the whole-genome identity set, eligible anchors are selected
deterministically in coordinate order with at least 10 kb between anchor
centers. These loci are separate evidence units for a later caller, but remain
nested within one target genome for this feasibility audit.

## Frozen endpoints and pass gates

The audit passes for a target only if all of the following hold:

1. at least 12 externally surviving independent anchor loci;
2. discovery-to-challenge anchor survival of at least 0.80;
3. at least 90% of selected anchors contain three or more surviving marker
   islands, providing redundancy beyond the minimum two-event definition;
4. no selected anchor overlaps the frozen v1--v5 exclusion mask;
5. every marker used by a selected anchor is single-copy in the target and
   absent from every other eligible assembly.

V6 caller development advances only if both HDE04 and HDE06 pass. The panel is
not enlarged or thresholds changed after anchor counts are inspected.

## Required artifacts

- frozen panel metadata, split assignments, checksums, and exclusions;
- guide tree and pairwise target-neighbor table;
- per-target discovery and challenge marker counts;
- complete eligible-island and selected-anchor tables;
- machine-readable gate decision and resource measurements;
- tests for canonicalization, copy counting, cohort isolation, prior-window
  exclusion, island merging, and gate evaluation;
- findings report explaining what the finite-panel result does and does not
  establish.
