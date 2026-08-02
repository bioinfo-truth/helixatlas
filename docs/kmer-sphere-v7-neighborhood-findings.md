# K-mer sphere v7 quality-aware neighborhood-edge findings

## Executive conclusion

Both preregistered neighborhood edges passed. V7 therefore advances to a
separately frozen, neighborhood-labelled read feasibility experiment:

| Target | Frozen label scope | Neighborhood genomes | Boundary gap | Surviving anchors | Anchor survival | Decision |
|---|---|---:|---:|---:|---:|---|
| HDE06 | five-member neighborhood edge | 5 | 0.2483 | 141 | 99.3% | pass |
| HDE04 | broad neighborhood edge | 46 | 0.1624 | 108 | 100.0% | pass |

This is a scope result, not a strain caller. It says the available catalog
supports many local paths that identify the larger neighborhoods containing
HDE06 and HDE04. It does not support terminal HDE06/HDE04 labels, distinguish
members inside either neighborhood, or establish sensitivity from reads.

## Why v7 differs from v6b

V6b failed because its two-member edges excluded closer fragmented genomes.
V7 removed contig count as a neighbor-discovery filter and included all 292
current 3--5 Mb RefSeq GCF assemblies returned by the official
[NCBI Datasets genome report API](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/api/)
for [*Segatella copri*, taxid 165179](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=165179&mode=Info).

CheckM completeness controlled how an assembly could be used. Of 292 genomes,
287 with at least 95% completeness formed the reference-quality stratum; five
lower-completeness BGI assemblies were held out as presence-only invalidators.
High fragmentation alone did not exclude Y7XP, Y7FG, MSK.21.44,
MGYG-HGUT-03697, or other biologically close assemblies.

The distance stage was completed before any v7 edge-marker scan. A
4,096-element canonical 21-mer sketch ranked neighbors, and the largest frozen
admissible target-distance gap defined each neighborhood. This is an
operational genomic-distance graph, not a recombination-aware phylogeny.

## Frozen neighborhoods

### HDE06

The HDE06 edge contains HDE06, Y7XP, Y7FG, 1A8_2, and MSK.21.44. These five
assemblies span four submitter cohorts. The furthest member has sketch distance
0.5776 from HDE06; the next genome, HDE04, is at 0.8259, giving a 0.2483 gap.

This resolves the v6b failure precisely: Y7XP, Y7FG, and MSK.21.44 were not
counterexamples to this five-member edge. They are members of it.

### HDE04

HDE04 belongs to a much broader neighborhood of 46 genomes from 13 submitter
cohorts. Its inner boundary reaches distance 0.6636; HDE06 is the first outer
genome at 0.8259, leaving a 0.1624 gap. Ncuspy 516,
MGYG-HGUT-03697, AF98-27, relevant gSpreadC assemblies, and many HF/iA genomes
belong inside this operational edge. Exact accessions are locked in the panel
artifact.

The correct HDE04 label is consequently far coarser than either a terminal
strain or the HDE04--Ncuspy pair proposed after v6.

## Marker results

A neighborhood marker had to be target-single-copy, exactly single-copy in at
least 80% of core-quality neighborhood members, supported by at least three
submitter cohorts, and absent from every core-quality genome outside the
neighborhood.

| Target edge | Target single-copy candidates | Required member support | Reference edge markers | Presence-only surviving markers | Marker survival |
|---|---:|---:|---:|---:|---:|
| HDE06 neighborhood | 3,953,192 | at least 4/5 | 712,220 | 711,694 | 99.93% |
| HDE04 neighborhood | 4,024,168 | at least 37/46 | 461,634 | 461,503 | 99.97% |

Every HDE06 reference marker was supported by three or four submitter cohorts;
304,917 occurred in exactly four neighborhood assemblies and 407,303 in all
five. HDE04 markers were supported by 7--13 submitter cohorts and 37--46
neighborhood genomes. Thus the marker sets represent shared neighborhood
evidence rather than target-private sequence.

The five low-completeness assemblies removed only 526 HDE06 markers and 131
HDE04 markers. Their strongest individual overlaps were 313 HDE06 markers in
OF03-3 and 53 HDE04 markers in OF03-3. Absence in these genomes was never
treated as confirming evidence.

## Local-anchor results

Overlapping marker k-mers were merged into event islands. Each usable island
required three exact markers, and each 150 bp anchor required two separated
islands, at least 60 bp marker span, and at least 10 kb between selected loci.
All prior v1--v5 coordinates remained masked.

| Target edge | Reference-selected anchors | Surviving anchors | Survival | Frozen minimum |
|---|---:|---:|---:|---:|
| HDE06 neighborhood | 142 | 141 | 99.3% | 12 and 80% |
| HDE04 neighborhood | 108 | 108 | 100.0% | 12 and 80% |

All surviving anchors passed copy, prevalence, submitter, outside-panel,
two-island, markers-per-island, spacing, and prior-coordinate checks. HDE06
lost one selected anchor after presence-only challenge; HDE04 lost none.

## Biological interpretation

V7 supports the central local-branch argument. Reads from conserved sequence
before or after a split cannot identify a strain and should remain unassigned.
In contrast, many locally phased paths lie on the edges separating the frozen
five-member HDE06 neighborhood and 46-member HDE04 neighborhood from the rest
of the current catalog.

The result also clarifies what "presence" can mean. These anchors may support
presence of the neighborhood, but they cannot prove that the exact HDE06 or
HDE04 isolate is present. Any caller that reports the terminal strain from
this evidence would overstate resolution.

## Decision and next experiment

`all_pass=true` and `advance_to_neighborhood_read_validation=true`. The next
experiment should use only the surviving v7 anchors and freeze a read-level
design with:

1. positive libraries drawn across multiple genomes and submitter cohorts
   inside each neighborhood, not only HDE04/HDE06;
2. hard negatives from the nearest genomes outside each boundary, all five
   low-completeness assemblies, the opposite neighborhood, repeats, paralogs,
   and unknown-strain mixtures;
3. whole-genome ungrouped reads, sequencing-error and abundance gradients, and
   library—not anchor—as the independent evaluation unit;
4. output labels restricted to `HDE06-neighborhood` and
   `HDE04-neighborhood`, with shared reads left unassigned; and
5. local branch density/band-width measurements used for evidence aggregation
   and abundance only after identity is established.

Because the same 292-genome catalog supplied distance-based scope definition
and exact testing, a new temporal catalog cohort remains necessary before any
claim of general open-set validation.

## Reproducible artifacts

- Frozen design: `docs/kmer-sphere-v7-neighborhood-preregistration.md`
- Frozen panel: `results/kmer_sphere_v7_neighborhood_panel.json`
- Audit: `results/kmer_sphere_v7_neighborhood_audit.json`
- Complete island and anchor tables:
  `results/kmer_sphere_v7_neighborhood_tables.json.gz`
- Quality-annotated 5-NN graph:
  `results/kmer_sphere_v7_neighborhood_graph.graphml`
- Summary figure: `results/kmer_sphere_v7_neighborhood_summary.png`
- Code: `kmer_sphere_v7_neighborhood_audit.py`
- Download script: `scripts/download_v7_neighborhood_panel.sh`
- Tests: `test_kmer_sphere_v7_neighborhood_audit.py`

The formal audit processed 292 assemblies in 273.8 seconds with 1.64 GB peak
RSS. All panel FASTA files, sketches, marker sets, tables, and graph artifacts
are checksum-locked.
