# K-mer sphere v7 assembly-quality-aware neighborhood-edge preregistration

Status: frozen on 2026-08-02 after the metadata, CheckM, and 21-mer distance
stage, and before any v7 neighborhood-edge 31-mer scan.

## Question and decision

V6b showed that a maximum-100-contig filter excluded the closest competitors
of both HDE targets. V7 therefore asks:

> When all current 3--5 Mb *Segatella copri* RefSeq assemblies participate in
> neighbor discovery, do HDE06 and HDE04 retain enough local paths to identify
> their smallest stable genomic-distance neighborhoods?

The two possible outcomes for each target are `neighborhood_edge` or
`unresolved`. Read-level feasibility work advances only if both targets pass,
and any later label must name the neighborhood rather than a terminal strain.
This audit cannot establish global uniqueness or clinical strain identity.

## Independent units and source universe

Assemblies from distinct BioSamples are the independent biological units.
K-mers, islands, and windows are nested measurements, not replicates.

The official NCBI Datasets genome report API returned 1,156 assembly reports.
After retaining current RefSeq GCF accessions assigned to taxid 165179 with
3--5 Mb total sequence, 292 assemblies remained. No assembly is excluded by
contig count. The exact accessions, BioSamples, submitters, CheckM fields,
FASTA SHA256 values, and sketch checksums are frozen in the v7 panel artifact.

## Quality roles

CheckM completeness, rather than contig count, determines whether an assembly
may supply absence and within-neighborhood support:

- `core_reference_quality`: CheckM completeness at least 95% and contamination
  either unreported or at most 5%;
- `presence_only_quality`: missing or below-95% completeness, or reported
  contamination above 5%.

An unreported contamination value does not erase a reported high-completeness
estimate. Contamination can create conservative extra presences, while low
completeness directly undermines absence evidence.

This metadata-only rule assigns 287 assemblies to core reference quality and
five to presence-only quality. All five presence-only assemblies are held
closed during reference marker definition. Their observed marker presences may
later invalidate a candidate, but their absences cannot confirm it.

## Operational neighborhood graph and frozen boundaries

Each assembly is represented by the 4,096 smallest hashes of distinct
canonical 21-mers. Pairwise sketch overlap supplies an operational genomic
distance. A five-nearest-neighbor graph is retained for visualization and
audit, but it is not a phylogeny: bacterial recombination and accessory-genome
history need not follow one tree.

For each target, non-self assemblies are ranked by sketch distance. Candidate
boundaries are adjacent rank gaps whose inner distance is at most 0.75 and
outer distance at most 0.90. The largest candidate gap is selected, and must
be at least 0.10. All assemblies inside the gap plus the target form the
neighborhood. This rule was fixed after distance inspection and before the
31-mer endpoint was computed.

It freezes:

- HDE06 neighborhood: five assemblies—HDE06, Y7XP, Y7FG, 1A8_2, and
  MSK.21.44. The last inner distance is 0.5776, the first outer distance is
  0.8259, and the boundary gap is 0.2483. All five pass core quality and span
  four submitter cohorts.
- HDE04 neighborhood: 46 assemblies spanning 13 submitter cohorts. The last
  inner distance is 0.6636, the first outer genome is HDE06 at 0.8259, and the
  boundary gap is 0.1624. Exact membership is frozen in the panel artifact.

No neighborhood member may be added or removed after edge-marker counts are
inspected.

## Copy-aware neighborhood-edge markers

For target `T`, the initial candidates are canonical 31-mers occurring exactly
once in the complete target assembly. A reference neighborhood-edge marker
must then:

1. occur exactly once in at least 80% of core-quality neighborhood members—at
   least 4/5 for HDE06 and 37/46 for HDE04;
2. receive exact single-copy support from at least three independent submitter
   cohorts; and
3. be absent from every core-quality assembly outside the frozen neighborhood.

After this set is frozen, the five presence-only outside assemblies are
opened. Any observed occurrence invalidates the marker. Reverse complements
are equivalent; ambiguous sequence creates no marker.

The prevalence rule asks for shared evidence across the neighborhood edge,
not a target-private marker. The submitter rule prevents one sequencing cohort
from supplying all branch support.

## Local anchors and prior-study independence

Overlapping exact marker 31-mers are merged into one event island. A usable
island must retain at least three marker k-mers. An eligible 150 bp anchor
requires:

- at least two non-overlapping usable islands;
- at least 20 bp between first and last island starts;
- at least 60 bp from first island start to last island end;
- no overlap with the 10 kb masks around v1--v5 truth windows; and
- at least 10 kb between selected anchor centers on the same contig.

Reference anchors are selected before the presence-only panel is opened. An
anchor survives only if it still satisfies every island and span rule using
surviving markers.

## Frozen gates

A target passes only when all of the following hold:

1. its adaptive neighborhood boundary gap is at least 0.10;
2. at least 12 independent anchors survive presence-only challenge;
3. at least 80% of reference-selected anchors survive;
4. every surviving anchor retains at least two islands, at least three exact
   markers per island, and the frozen span rules;
5. no anchor overlaps a prior-study mask; and
6. every retained marker satisfies prevalence, submitter, copy, and outside-
   panel rules.

V7 advances to a separately preregistered neighborhood-labelled read
feasibility experiment only if both HDE06 and HDE04 pass. Because the same
catalog supplied distance-based scope definition and exact testing, even a
pass remains a candidate edge requiring future temporal catalog confirmation.
Thresholds, quality roles, and memberships cannot change after marker results
are opened.

## Required artifacts

- frozen 292-assembly metadata/quality panel and neighborhood memberships;
- quality-annotated five-nearest-neighbor graph;
- per-target prevalence, submitter, reference-marker, challenge-marker, island,
  and anchor tables;
- machine-readable gates and resource measurements;
- tests for quality classification, gap selection, exact copy counts,
  prevalence/source support, presence-only invalidation, anchor structure, and
  artifact integrity;
- a findings report that distinguishes an operational distance neighborhood
  from a recombination-aware phylogenetic clade.
