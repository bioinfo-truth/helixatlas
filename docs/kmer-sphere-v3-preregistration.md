# K-mer sphere v3 preregistration

Status: frozen before any v3 detector output was inspected.

## Question

Can complete, ungrouped paired-end whole-genome reads be assigned to local
neighbourhoods of the implicit k-mer sphere, so that the already-frozen local
bubble caller retains genuine HDE06--HDE04 branches without producing an
unacceptable number of branches elsewhere in the genome?

This experiment tests candidate-locus discovery and read assignment. It does
not test whether a local bubble caller can work after simulator coordinates
have already isolated a 2 kb window; that easier task is retained only as a
ceiling.

## Frozen data boundary

- Major strain: *Segatella copri* HDE06 (`GCF_019249655.2`).
- Minor strain: *S. copri* HDE04 (`GCF_019249805.2`).
- Read length: 150 bp; paired fragments: normal mean 350 bp, standard
  deviation 30 bp, truncated to at least 300 bp.
- Core libraries:
  - 20x HDE06 / 0x HDE04 / 0.2% substitution error;
  - 15x HDE06 / 5x HDE04 / 0.2% substitution error;
  - 95x HDE06 / 5x HDE04 / 1% substitution error.
- Development and held-out libraries use independent random seeds. Three
  held-out replicates are required per condition.
- V1, v2 smoke, and v2 held-out windows are excluded by 10 kb on both genomes.
  V3 development and held-out truth windows are then sampled, before detector
  output, from the remaining shared unique anchors. Four windows each from
  low, medium, and high 21-mer divergence strata are assigned to each split.
  Conserved windows are not required because the entire major-only genome is
  now the negative control.

The simulator keeps origin and coordinate records in a separate evaluation
table. Neither frontend nor bubble caller receives strain labels, source
coordinates, target coordinates, or the HDE04 sequence.

## Frozen methods

### External-pangenome frontend

The full HDE06 assembly is an allowed external anchoring template. Canonical
minimizers from 2 kb bins, stepped every 1 kb, form an inverted index. A read
pair votes jointly for bins; ambiguous votes are retained only when they form
a short contiguous interval. Mate propagation and one-bin bounded gap
bridging may recover a missing flank. The HDE04 assembly and all truth-window
coordinates are forbidden. The HDE06 bin sequence is not passed into the
local bubble caller; after assignment this frontend uses the same no-template
caller as the reference-free frontend.

### Reference-free global unitig frontend

An independent, unlabeled, HDE06-only training library is simulated once and
frozen before held-out testing. Its ordered minimizer transitions form a
weighted graph. Transitions below the frozen support threshold are removed,
and maximal non-branching paths are compressed into unitigs. Unitigs are
partitioned into overlapping local chunks and indexed by their minimizers.
Held-out read pairs vote for these chunks exactly as in the external
frontend. No genome sequence, genome coordinate, isolate label, or held-out
read is used to construct this index.

This is reference-free at inference, but it is not de novo discovery from a
single sample: it uses an independent unlabeled training library. Results
must be described with that limitation.

### Local sphere and bubble call

Each accepted chunk is a local weighted k-mer sphere: nodes are `(k-1)`-mers,
edges are observed k-mers, and edge weight is read and independent-fragment
support. Edges below the frozen count threshold are suppressed. Maximal
one-in/one-out paths are unitig-compressed. Only paths that diverge and rejoin
within the local chunk are eligible; mate evidence may bridge at most one
missing 1 kb chunk. The frozen v2 configuration is `k21_c2_f4`: k=21,
minimum edge count 2, at least four independent fragments, and the frozen
self-unitig score threshold 2.05.

The coordinate ceiling receives only reads whose hidden origin overlaps the
preselected 2 kb truth window and runs the same `k21_c2_f4` caller. It is not
a deployable method.

## Frozen output and sample call

A candidate bubble is called only when the v2 structural checks pass:
independent fragments >=4, alternate-path continuity >=0.80, both flanks
rejoin, and score >=2.05. No threshold is tuned on v3 development or held-out
data.

A positive sample call requires at least three called, non-overlapping truth
loci and a coefficient of variation <=0.50 for alternate fractions across
those loci. Multiple calls within 2 kb count once. A library with too few
eligible assigned loci is an abstention, not a negative.

## Primary metrics

1. Fraction of truth-window read pairs assigned to a candidate chunk.
2. Fraction of ceiling-positive truth bubbles retained by each frontend.
3. False called bubbles per megabase of callable major genome.
4. Sample detection rate in each core condition.
5. Across-locus alternate-fraction coefficient of variation.
6. Locus and sample abstention rates.
7. Wall time and peak resident memory.

Secondary diagnostics are candidate chunks per megabase, minimizer ambiguity,
raw versus retained k-mer edges, unitig counts and lengths, and bounded-gap
rescues.

## Frozen gates

The v3 frontend gate passes only if all of the following hold on held-out
libraries:

1. The coordinate ceiling calls at least 75% of nonconserved 20x/5x truth
   windows; otherwise the dataset is declared underpowered and no frontend
   conclusion is made.
2. At 20x/5x, the external frontend retains at least 60% and the
   reference-free frontend at least 40% of ceiling-positive bubbles.
3. Both frontends make sample calls in at least two of three 20x/5x
   replicates.
4. Neither frontend calls any of the three 20x/0x libraries positive.
5. Each frontend produces at most 0.50 false bubbles per callable megabase in
   20x/0x libraries.
6. For called positive libraries, median alternate-fraction CV is <=0.50.
7. At 100x/5x/1% error, each frontend calls at least one of three libraries.
   Calls outside the preselected truth windows are reported as off-panel and
   are not labelled false: HDE06--HDE04 contains real natural differences
   across the rest of the genome. False bubbles per callable megabase are
   estimated from the 20x/0x single-strain libraries.
8. Peak RSS stays below 16 GB and a library completes without manual
   intervention.

Failure of a gate is reported as a result; thresholds are not relaxed.
Expansion to additional isolate pairs or a larger coverage/error matrix occurs
only if all gates pass.

## Reporting

The machine-readable result must include seeds, assembly checksums, frozen
parameters, every library/locus call, confusion counts, gate decisions,
runtime, memory, and an explicit leakage audit. Plots must distinguish the
coordinate ceiling from deployable frontends. The report must state whether
the result validates only local branch recovery, candidate-locus discovery,
or both.
