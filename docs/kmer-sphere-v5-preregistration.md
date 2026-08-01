# K-mer sphere v5 candidate-path preregistration

Status: frozen before any v5 candidate annotation, development result, or
held-out output was inspected. V1--v4 results are historical mechanism evidence;
they are not v5 observations.

### Logged pre-panel feasibility amendment

The original draft requested four low-, four medium-, and four high-divergence
windows per split. A deterministic panel-only audit found that excluding all
v1--v4 windows by the already-frozen 10 kb rule leaves zero eligible
low-divergence anchors (versus 20 mutually disjoint medium and 110 high
candidates). This is a finite-panel constraint, not detector output. Before
creating the v5 panel or inspecting any v5 evidence, the allocation was changed
to six medium and six high windows per split. The total 12+12 window count,
10 kb exclusion, development/held-out separation, and all analysis gates remain
unchanged.

## Decision question

Can fragment-level multi-site phase, complete-path localization, an explicit
error likelihood, and local branch-mass conservation distinguish a genuine
low-abundance strain path from sequencing-error and paralog paths without
using the minor-strain reference?

V5 keeps the v4 read-to-neighbourhood frontends and frozen `k21_c2_f4` local
candidate boundary. A local branch remains candidate generation only. A sample
call always requires at least three non-overlapping candidate loci compatible
with one minor abundance.

## Independent units, blocking, and data boundary

- The independent replicate is a complete simulated paired-end whole-genome
  library. Reads, candidate branches, and truth loci are nested observations.
- External-pangenome and reference-free frontends receive the same library and
  seed and form a paired block. Frontend-specific chunks are not replicates.
- Core development uses three libraries per condition; held-out confirmation
  uses five fresh libraries per condition.
- Development and held-out use disjoint seeds and 12 disjoint truth windows
  each: six medium- and six high-divergence HDE06--HDE04 windows.
- Every v1--v4 truth window is excluded by 10 kb in both genomes before the v5
  panel is frozen.
- Algorithm-facing reads contain only opaque fragment identifiers, sequences,
  and mate numbers. HDE04 sequence, source strain, coordinates, and truth
  membership are evaluation-only.
- The external frontend may use HDE06 sequence. The reference-free frontend may
  use only the independently simulated unlabeled HDE06 training library.

Core conditions retain the v4 stress matrix:

| Condition | HDE06 | HDE04 | Substitution error |
|---|---:|---:|---:|
| Standard negative | 20x | 0x | 0.2% |
| Standard positive | 15x | 5x | 0.2% |
| Stress negative | 100x | 0x | 1.0% |
| Stress positive | 95x | 5x | 1.0% |

## Candidate-path evidence

For every frozen local candidate, V5 rescans only reads assigned to its
neighbourhood and records:

- a deterministic global alignment of dominant and alternate graph paths;
- distinct edit events and alternate-marker sets assigned to each event;
- the opaque fragment-by-event support matrix, mate and orientation diversity;
- the number of fragments jointly supporting separated alternate events;
- complete dominant-context copy/localization diagnostics;
- path-versus-error log10 likelihood ratio;
- left/right path fractions, shared-flank counts, split mass, mass residual,
  and effective band-width CV;
- evaluation-only truth membership in a separate scoring field.

Opaque fragment identifiers are retained only to make phase and permutation
auditable. They contain no simulator source prefix or coordinate.

## Frozen P/G/L/B modules

All sixteen combinations of four binary modules are evaluated on one candidate
table. This is a full 2^4 factorial, so main effects and interactions are not
aliased.

### P: multi-site fragment phase

- at least two distinct path edit events;
- maximum event separation at least 20 bp;
- at least four distinct fragments each jointly support two qualifying events;
- the joint-support fragments include both mates or both observed sequence
  orientations across the locus.

### G: complete-path localization

- External frontend: the canonical dominant context consisting of incoming
  flank, dominant branch path, and outgoing flank occurs exactly once in the
  allowed HDE06 assembly.
- Reference-free frontend: at least 80% of context 21-mers occur in the
  independent training model, their median support is within 0.5--1.8 times
  the frozen single-copy mode, and their 90th-percentile support is at most
  three times that mode.

### L: error-versus-haplotype likelihood

For the union of dominant- and alternate-supporting fragments, compare a
minor-haplotype Bernoulli likelihood (minor fraction constrained to
`[0.02, 0.35]`) with an independent substitution-error likelihood. The error
probability is the known simulated per-base error raised to the median number
of jointly supported edit events. Require `log10 LR >= 6`. For a one-event
candidate, alternate-support fragments enter the likelihood but cannot pass P.

### B: branch mass conservation

- at least four alternate-support fragments on both the left and right halves
  of the alternate path;
- absolute left/right alternate-fraction difference <=0.08;
- maximum normalized difference between incoming-flank mass, split-path mass,
  and outgoing-flank mass <=0.35.

Band width is reported as the CV of these local fragment masses. It is an
uncertainty/dispersion measurement, not a strain label.

## Mandatory sample model

Unlike v4, co-abundance is not optional. After fixed 2 kb neighbourhood
deduplication, eligible candidate fractions must lie in `[0.02, 0.35]`. A
sample call requires at least three loci within `max(0.015, 0.25*q)` of one
robust shared fraction `q`, with across-locus CV <=0.30. Fewer than three loci
or an undefined CV is an abstention, never a pass.

## Mechanism controls

Each split contains one independently seeded library per frontend for:

1. a new 2 kb, 2%-divergent HDE06 paralog appended outside both frozen indexes;
2. a major-only 100x/1% library with a 5% fragment subset receiving recurrent,
   two-site context-linked substitutions in a 2 kb tract;
3. a positive-derived phase permutation: event support is independently
   permuted among opaque fragments within each candidate, preserving each
   event's marginal support and local branch density;
4. a heterogeneous positive with alternating genomic blocks receiving
   approximately 1x versus 9x minor coverage at constant 15x major coverage.

The paralog, clustered-error, and phase-permuted controls must not be called.
The heterogeneous control must abstain under the shared-abundance model.

## Development selection

A selectable configuration must first achieve on development core libraries:

- coordinate-ceiling power >=0.75;
- pooled standard-positive retention >=0.90 external and >=0.80
  reference-free;
- standard-positive calls in at least two of three libraries per frontend.

If none is feasible, `advance_to_heldout=false` and held-out execution is
forbidden. Among feasible configurations, selection is lexicographic:

1. minimize the maximum false branch signatures/Mb over all core negative,
   paralog, clustered-error, and phase-permuted libraries;
2. minimize sample calls over those negative controls;
3. minimize calls in the heterogeneous-abundance control;
4. maximize stress-positive calls, then standard-positive calls;
5. maximize pooled truth-branch retention;
6. prefer fewer enabled modules, then lexical configuration name.

The selected configuration, panel checksum, development candidate checksum,
all thresholds, and mechanism-control checksums are locked before held-out.

## Held-out success gates

Both frontends must satisfy every applicable gate:

1. coordinate-ceiling power >=0.75;
2. standard-positive retention >=0.90 external and >=0.80 reference-free;
3. standard-positive calls >=4/5 and stress-positive calls >=3/5;
4. zero calls in all standard-negative, stress-negative, paralog,
   clustered-error, and phase-permuted libraries;
5. every negative/control library <=0.50 branch signatures/Mb;
6. heterogeneous-abundance libraries abstain;
7. median absolute minor-fraction error <=0.05 and median across-locus
   abundance CV <=0.30 in called core positives;
8. peak RSS <16 GB and every frozen library completes without intervention.

All mandatory gates must pass before biological panel expansion. Thresholds
are not relaxed after held-out inspection. Failure is a result.

## Required artifacts

- frozen v5 panel and exclusion audit;
- full development and held-out candidate-path tables;
- sixteen-configuration development factorial and locked selection;
- full mechanism-control results and permutation audit;
- held-out gate table, statistical summary, PNG/PDF publication figure;
- leakage/resource/checksum audit, tests, findings report, and updated README.
