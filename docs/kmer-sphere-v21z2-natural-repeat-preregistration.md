# V21z.2 natural-repeat phase quotient preregistration

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/126>

## Relationship to V21z

V21z was a revealed-development stress audit of the V21y placement-conditioned
disjunctive phase factor on natural exact repeats. Its original run published
four failed frozen gates; a transparent post-outcome diagnostic then attributed
two of those failures to a runner geometry defect and two to fixture-derived
secondary gates that do not transfer. The original V21z result, its four failed
gates, and the diagnostic remain immutable.

V21z.2 is a fresh freeze that re-files the stress audit with (a) the geometry
invariant made explicit, (b) the two non-transferring secondary gates replaced
by principled ones defined before outcomes, and (c) six fresh genomes. It is
not a gate repair of V21z on the revealed panel.

## Question and inference boundary

With a correct realized-insert geometry and re-derived secondary contracts, does
the unchanged V21y max/OR phase mechanism satisfy the natural-repeat stress
audit gates on six fresh complete RefSeq genomes?

This is a revealed-development stress audit. A pass supports the quotient
representation on natural repeat structure; it does not authorize V22, replace
V19, or establish production or general copy-number qualification.

## Independent unit and nesting

The source genome is the independent unit; locus, arm, and technical layout are
nested within it. Six fresh complete RefSeq genomes each contribute one natural
same-contig exact-repeat locus. Matched randomization is used across paired and
unlinked arms.

## Frozen panel-selection rule

Identical to V21z except the exclusion set and seed are new:

- pool: a fresh RefSeq bacteria assembly summary snapshot (URL and SHA-256
  frozen), filtered to complete/latest/full reference or representative
  genomes;
- history: every `GCF_` accession referenced by repository artifacts at the
  freeze commit, plus the six V21z panel accessions;
- exclusion: no exact accession overlap, no candidate-to-history FastANI hit at
  the 80% reporting floor (pyfastani 0.6.2), maximum non-self candidate-pair ANI
  below 95%;
- one candidate per genus in seeded order; a candidate needs one valid natural
  repeat locus (V21z locus rule, unchanged); deterministic seed `2026082300`.

## Frozen geometry invariant

Materialized reads realize the frozen 210 bp insert exactly. With PE100, a
paired molecule uses a 110 bp start separation: the near molecule ends copy-1
R1 ten bases before the copy end and starts R2 at the spacer boundary; the far
molecule mirrors this at copy 2 and the downstream margin. Read-start jitter
0/5 is applied to both starts together. This removes the V21z runner's
repeat-length-dependent insert artifact.

## Frozen replay design

Unchanged from V21z: V21t -> V21u -> V21y -> local Top-K, PE100 exact Q40,
insert mean 210 (sd 10 narrow, flat symmetric control), jitter 0/5, top_k 16,
phase weight 1.0, the same eight arms, 48 design cells / 96 evaluations, and
the same hard resource limits (local space <= 32, queue <= 64, per-arm <= 0.5 s,
RSS < 2 GiB). No entropy pruning, adaptive K, posterior cutoff, biological hard
threshold, reference candidates, or global hypothesis product.

## Frozen gates (re-derived, defined before outcomes)

All V21z safety, invariance, ambiguity, redundancy, unlinked, major-only,
equal-conflict, and regression gates are retained. Two gates change:

1. `placement_network_bounded`: the universal synthetic-fixture value 4 is
   replaced by a structural bound computed from the frozen carrier before
   outcomes:
   `maximum_placement_network_assignment_count <= 2 * reads_per_arm * copy_multiplicity + 2`,
   where `copy_multiplicity = 2` (the frozen two-copy repeat) and
   `reads_per_arm` is read from the frozen arm specification (maximum 4). The
   frozen constant is therefore 18. Hard runtime, queue, space, and RSS limits
   remain and are independently enforced.

2. `unique_coordinate_phase_gain_exact`: the requirement that
   paired-minus-unlinked *total* margin equal exactly the one-unit phase weight
   is removed as conflated with insert geometry. It is replaced by two exact
   contribution checks: the phased unique-coordinate truth is uniquely rank 1,
   and the phase factor contributes exactly one unit of mass and is evaluated
   exactly once (the latter is already covered by the mass/single-evaluation
   gates and is re-asserted per arm).

## Stopping rule

Freeze accessions, FASTA hashes, loci, seeds, layouts, and all gates before any
read outcome is generated. Run once and publish every failed gate without
changing the panel, pipeline, thresholds, seeds, or exclusions. Fixture or
audit defects may be fixed transparently with an amendment recorded before the
accepted replay.
