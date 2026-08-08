# K-mer sphere V16 unselected natural-genome preregistration

## Question and claim boundary

V16 asks whether the frozen V15b flank composite has independent discriminatory
value beyond matched branch-only o6/t6 on complete genome-derived libraries when
no anchor, read, pair, library or genome is selected by caller outcome.

The confirmatory panel is the eight V14 holdout genomes that were not materialized,
scanned or used for V15b threshold selection: four HDE04-positive genomes and four
closest strict-negative genomes.  The frozen 292-genome V7 catalog contains no
additional HDE06 neighborhood genome beyond those already used by V15b.  V16 can
therefore confirm or reject HDE04/negative incremental value, but cannot authorize
a general HDE06 or production promotion.

## Experimental unit and frozen panel

The genome is the biological unit.  Depth, context and FASTQ seed are repeated
technical conditions nested within genome and are never counted as independent
replicates.

Confirmatory HDE04 genomes:

- `GCF_024329925.1`
- `GCF_027664145.1`
- `GCF_050314935.1`
- `GCF_052117545.1`

Confirmatory strict negatives:

- `GCF_019127365.1`
- `GCF_019249755.2`
- `GCF_026015505.1`
- `GCF_036938395.1`

The panel, FASTA hashes, fold-specific V14 branch signatures, V15b marker-generation
algorithm, fixed callers, read model, run order and gates are frozen before flank
markers or read outcomes are generated.  Every fold excludes its test accession
from branch and flank marker training.

## Whole-genome library design

Reads use the V15a model: uniform whole-genome PE150 fragments, 350-bp insert,
0.2% independent substitutions and gzip FASTQ/manifest serialization.

Each positive genome is evaluated at 0, 0.1, 0.25 and 0.5x, in two contexts and two
technical seeds:

1. `outside_background`: DSM 18205 background fills total coverage to 10x;
2. `opposite_neighborhood_10x`: the frozen HDE06 reference neighborhood is present
   at 10x.

Each strict-negative genome is evaluated alone at 10x in two seeds.  This yields 72
libraries.  Reads are generated uniformly from complete assemblies; there is no
candidate-pair or evidence-conditioned selection.

## Frozen callers

Three rules are compared without tuning:

- production `sparse_o8_t8_c050`;
- baseline-or-rescue with matched branch-only o6/t6/c0.50;
- baseline-or-rescue with frozen `flank_o6_t6_s2_u4`.

The flank markers use the V15b training-only construction with 150 bp per side,
minimum core prevalence and submitter support, single copy in the source reference,
and at least five markers per side.  The test genome is excluded independently in
every fold.

## Outcomes and frozen decision rule

For each caller, report technical-library target calls, genome-level success and
strict-negative false calls.  At each positive genome/depth, genome success requires
at least three of four context-by-seed libraries to call the truth label.

Flank promotion has independent confirmatory support only if all hold:

1. at least one branch-only strict-negative false call is rejected by the flank
   composite;
2. the flank composite makes zero strict-negative false calls;
3. the flank composite loses zero true target calls relative to branch-only at 0.25
   and 0.5x;
4. all four HDE04 genomes succeed at 0.5x under the flank composite;
5. all fold-exclusion, FASTQ reconciliation and branch-count equality audits pass;
6. peak RSS remains below 16 GB.

If the branch-only rule makes no negative errors, criterion 1 fails: absence of an
opportunity to demonstrate specificity is not counted as flank benefit.  If V16
does not support promotion, the production eight-anchor caller remains unchanged.
Even a V16 pass cannot promote production because independent HDE06 and wet-lab
evidence remain absent.

## Required artifacts

- frozen contract and compatible marker-build contract;
- fold-specific training-only flank marker inventory;
- checksum-recorded materialized FASTQ outcomes;
- library- and genome-level three-caller comparison;
- attribution table, figure, findings and automated tests.

