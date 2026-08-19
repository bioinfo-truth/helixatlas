# V21k ANI-cluster-disjoint qualification preregistration

Issue: [#110](https://github.com/bioinfo-truth/helixatlas/issues/110)

## Question and inference boundary

Does the unchanged V21j5 exact shared-suffix implementation retain its functional,
safety, and local-resource behavior on six newly sourced complete RefSeq genomes
outside every genome cluster previously referenced by the project?

This is a one-time synthetic structural qualification. A pass supports
generalization of the representation and computational envelope across new genome
backgrounds. It does not establish performance on natural clinical mixtures,
unknown abundance distributions, real sequencing batches, or a production caller.

## Independent unit, blocking, and controls

The source genome is the independent unit. Locus/context, library geometry, sample
type, and arm are nested observations and are not counted as independent genomes.
The six genomes are blocked across all three contexts, both geometries, and both
sample types. Correct and deterministic half-rotation broken-link arms use the
identical read multiset within each cell.

Genome-macro rates are the primary summaries. The narrow paired effect also uses
an exact one-sided sign-flip test on six genome-level mean correct-minus-broken
differences. The frozen run order and all simulation seeds are deterministic.

## Frozen panel-selection rule

Selection may use assembly metadata, sequence completeness, accession exposure,
and whole-genome distance only. Caller outputs are unavailable during selection.
Each assembly must be a current complete RefSeq reference genome, absent from the
repository history snapshot at commit `5eebfab`, and outside a 95% ANI cluster of
every historical genome and every other candidate.

The frozen panel is:

| Accession | Organism | Species taxid |
|---|---|---:|
| `GCF_000005845.2` | *Escherichia coli* K-12 MG1655 | 562 |
| `GCF_000006765.1` | *Pseudomonas aeruginosa* PAO1 | 287 |
| `GCF_000006945.2` | *Salmonella enterica* LT2 | 28901 |
| `GCF_000009045.1` | *Bacillus subtilis* 168 | 1423 |
| `GCF_000013425.1` | *Staphylococcus aureus* NCTC 8325 | 1280 |
| `GCF_000240185.1` | *Klebsiella pneumoniae* HS11286 | 573 |

The preregistered selection audit uses pyfastani 0.6.2. It must show zero exact
accession overlap, no candidate-to-history hit at FastANI's 80% reporting
threshold, and maximum non-self candidate-pair ANI below 95%.

## Frozen replay

Reuse the V21j5 panel shape and caller without parameter changes:

- six genomes, three loci/contexts, two geometries, two sample types;
- 72 cells and paired correct/broken arms, for 144 arm rows;
- PE150, 10x major plus 4x alternate, error rate 0.002;
- gapped-narrow 420 +/- 15 bp and gapped-wide 420 +/- 60 bp fragments;
- pair-independent E0, coordinate-lifted resolution blocks, symbolic local
  factors, and late-bound exact shared-suffix paired refinement;
- no materialized complete paths, rank pruning, or reference candidates.

## Frozen gates

All gates are conjunctive:

- at least 25/36 positive cells are E0 truth-observable;
- narrow correct recovery at least 11/18 and correct-minus-broken at least 10/18;
- wide correct recovery at least 10/18 and correct-minus-broken at least 6/18;
- every context correct-minus-broken delta is non-negative;
- observable correct recovery is 100% in both geometries;
- narrow exact genome-clustered one-sided sign-flip p-value at most 0.05;
- no-target and chimera H1 at most 0.02;
- zero wrong exact calls, resource abstentions, source reuse, rank pruning, or
  reference candidates;
- every paired output is an E0 subset and changes no carrier state;
- maximum stored carrier objects at most 47,152;
- maximum unique visited suffix states per arm at most 200,000;
- maximum cell time at most 10 seconds and peak RSS below 2 GiB.

## Stopping rule

Freeze accessions, FASTA hashes, loci, run order, seeds, source hashes, and all
gates before caller outcomes are generated. Run once. Publish every failed gate
without changing the panel, caller, thresholds, or exclusions. A pass advances
V21j5 from development-equivalent to synthetic genome-disjoint qualified; a
failure retains V21i3 as the qualified development baseline and publishes the new
boundary.
