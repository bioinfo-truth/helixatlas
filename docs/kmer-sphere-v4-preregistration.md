# K-mer sphere v4 branch-identifiability preregistration

Status: core design frozen before any v4 candidate evidence or detector
output was inspected. The development-selection feasibility amendment below
was recorded after an engineering quick run but before any preregistered
development library was run.

### Logged pre-development amendment

The initial lexicographic rule minimized negative branch rate before
considering sensitivity. That rule has a design-level degeneracy: a
configuration that rejects every branch wins even though it cannot test the
scientific hypothesis. Before formal development, selection was therefore
constrained by the already-frozen standard-positive advancement thresholds;
no threshold was estimated from the quick output.

A selectable configuration must first achieve, on development libraries:

- pooled standard-positive retention >=0.90 externally and >=0.80
  reference-free;
- standard-positive sample calls in at least two of three libraries for each
  frontend;
- coordinate-ceiling power >=0.75.

The original lexicographic rule is applied only among configurations that
meet these constraints. If none is feasible, development records
`advance_to_heldout=false`; no held-out library is inspected. The engineering
quick run is excluded from all development estimates and all confirmatory
claims.

## Question

Can a branch-identifiability layer distinguish genuine minor-strain paths
from repeat-, paralog-, copy-number-, and recurrent-error-induced paths in
complete ungrouped paired-end whole-genome reads?

V4 does not change the v3 read-to-neighbourhood frontends or the frozen
`k21_c2_f4` local bubble discovery rule. It changes the evidence unit from
"a supported rejoining bubble" to:

```
copy-compatible left flank -> fragment-linked alternate path
                           -> copy-compatible right flank
```

A sample call additionally requires multiple non-overlapping evidence units
to support one shared minor abundance.

## Data boundary and independent units

- Major strain: *Segatella copri* HDE06 (`GCF_019249655.2`).
- Minor strain: *S. copri* HDE04 (`GCF_019249805.2`).
- Read length: 150 bp; paired fragments: normal mean 350 bp, standard
  deviation 30 bp, truncated to at least 300 bp.
- The independent replicate is a complete simulated whole-genome library.
  Candidate branches and truth loci are observations nested within a
  library, not independent replicates.
- Both frontends receive the same deterministic library seed and are compared
  as a paired block. Frontend-specific chunks are not paired observations.
- V1, v2, and v3 windows are excluded by 10 kb on both genomes. V4 then
  freezes 12 development and 12 held-out 2 kb windows: four each from low,
  medium, and high 21-mer-divergence strata.
- Development and held-out libraries use disjoint seeds. Development results
  select one identifiability configuration. That configuration and every
  threshold are then locked before held-out execution.
- V3 held-out results are mechanism-generating historical data only. They
  may not be counted as v4 development or held-out evidence.

The four core conditions are:

| Condition | HDE06 | HDE04 | Substitution error |
|---|---:|---:|---:|
| Standard negative | 20x | 0x | 0.2% |
| Standard positive | 15x | 5x | 0.2% |
| Stress negative | 100x | 0x | 1.0% |
| Stress positive | 95x | 5x | 1.0% |

Development uses three independent seeds per condition. Confirmatory
held-out validation uses five new seeds per condition.

A secondary development-only paralog challenge duplicates a 2 kb HDE06
tract, introduces substitutions at 2% of positions in the duplicate, and
simulates a 20x HDE06-only library from the augmented assembly. It is a
mechanism control, not part of the primary advancement gate.

## Leakage boundary

Algorithm-facing reads contain only read name, sequence, and mate linkage.
They do not contain strain labels or simulator coordinates.

The external-pangenome frontend may use HDE06 sequence and exact HDE06
canonical 21-mer copy number. It may not use HDE04 sequence.

The reference-free frontend may use only an independent, unlabeled HDE06-only
training library. Its copy-number proxy is distinct-fragment support of
canonical 21-mers relative to the training library's single-copy support
mode. It may not use genome coordinates or either assembly sequence at
inference.

HDE04 sequence, strain origin, source coordinates, truth windows, and
simulator provenance are evaluation-only. No truth field participates in
candidate filtering, configuration selection, abundance fitting, or sample
calling.

## Frozen local discovery and candidate record

The v3 frontends and the `k21_c2_f4` discovery rule remain frozen:

- k=21;
- retained edge count >=2;
- at least four independent alternate-supporting fragments;
- alternate-path continuity >=0.80;
- two-sided graph rejoin;
- self-unitig score >=2.05.

For every discovered candidate, including candidates later rejected by an
identifiability module, v4 records:

- branch and rejoin nodes;
- dominant and alternate path sequences;
- dominant- and alternate-specific canonical 21-mers;
- distinct fragment support for both paths;
- fragment-ratio abundance;
- left and right external flank markers;
- marker copy-number or training-support estimates;
- alternate-supporting mate counts and orientation counts;
- graph path length, continuity, edge support CV, and chunk identity;
- evaluation-only truth membership in a separate scoring field.

As in v3, "discovered candidate" means the single highest-ranked bubble that
passes the frozen local rule in a chunk. Counts of all lower-ranked structural
bubbles are retained as chunk diagnostics, but they are not promoted to
independent candidate branches.

Full candidate evidence is retained in a machine-readable artifact; it is not
reduced to a small example list.

## Identifiability modules and factorial screen

The four binary modules form a full `2^4 = 16` factorial. They are evaluated
post hoc on the same candidate table, so the screen does not rerun simulation,
assignment, or local graph construction.

### U: copy compatibility

- External frontend: both external flank markers occur exactly once in the
  allowed HDE06 assembly.
- Reference-free frontend: both flank markers have nonzero training-fragment
  support no greater than 1.8 times the frozen single-copy support mode.

### F: two-flank fragment linkage

The alternate path must have at least two path-specific canonical 21-mers.
At least four distinct fragments must support the alternate-specific markers,
and the pooled alternate-supporting fragments must include both mate numbers.
Both external graph flanks must be present. This module does not inspect
genome coordinates.

### E: recurrent-error consistency

The alternate path must be supported in both sequence orientations, no single
alternate-specific marker may account for more than 80% of alternate
fragments, and fragment-ratio abundance must be at least 0.02. The orientation
test is performed on observed read strings before the graph's automatic
reverse-complement expansion.

### C: global co-abundance

Candidate loci are first deduplicated within the frozen 2 kb neighbourhood
radius. A robust shared minor fraction is fit from fragment-ratio abundances
in `[0.02, 0.35]`. At least three non-overlapping loci must lie within
`max(0.02, 0.35*q)` of one shared fraction `q`, with abundance CV <=0.35.
The number of matching loci is optimized first, then median absolute
deviation, without access to truth windows. A sample with fewer than three
eligible loci abstains.

The upper bound makes this explicitly a minor-strain detector. Equal mixtures
are outside the validated scope.

## Development selection

All 16 configurations are scored on development libraries. After applying
the logged feasibility constraint above, selection is lexicographic and
frozen:

1. minimize the maximum false bubbles per callable Mb across both negative
   conditions and both frontends;
2. minimize negative sample calls;
3. maximize standard-positive sample calls;
4. maximize stress-positive sample calls;
5. maximize pooled ceiling-bubble retention;
6. prefer fewer enabled modules if all preceding quantities tie;
7. break any remaining tie by the lexical configuration name.

The selected configuration is written to
`results/kmer_sphere_v4_selection.json` with the development candidate-table
checksum. The held-out command must read that artifact and refuse to run if
its identity or checksum does not match.

## Primary held-out metrics

1. False deduplicated branch signatures per callable Mb in both negative
   conditions.
2. Sample false calls in both negative conditions.
3. Standard- and stress-positive sample detection.
4. Retention of coordinate-ceiling-positive truth branches.
5. Truth-read assignment coverage, which should remain unchanged from v3.
6. Shared minor-fraction error relative to the simulated mixture fraction.
7. Locus and sample abstention.
8. Peak resident memory and wall time.

Mechanistic secondary metrics are repeat-enrichment among rejected branches,
rejection counts per module, mate/orientation balance, fragment-ratio versus
edge-ratio abundance CV, and performance in the synthetic paralog challenge.
Band width is reported as an uncertainty covariate and is not required to be
constant across loci.

## Frozen advancement gates

All gates are evaluated separately for both frontends unless stated:

1. The coordinate ceiling calls at least 75% of standard-positive held-out
   truth windows.
2. Standard-positive retention is at least 90% externally and 80%
   reference-free.
3. At least four of five standard-positive libraries are called.
4. At least three of five stress-positive libraries are called.
5. No standard-negative or stress-negative library is called positive
   (`0/5` in each condition).
6. Every negative library has at most 0.50 false deduplicated branch
   signatures per callable Mb.
7. In called positive libraries, the median absolute shared-fraction error is
   at most 0.05 and median across-locus abundance CV is at most 0.35.
8. Peak RSS remains below 16 GB and every library completes without manual
   intervention.

All mandatory gates must pass before biological panel expansion. Thresholds
are not relaxed after held-out output is inspected. Failure is a result.

## Required artifacts

- Frozen panel and exclusion audit.
- Full development candidate table.
- Sixteen-configuration development ablation summary.
- Locked configuration selection with checksums.
- Full held-out candidate table and held-out calls.
- Statistical summary and a publication figure showing the
  specificity-retention tradeoff and condition-level sample calls.
- Leakage audit, resource measurements, tests, and a findings document that
  reports every frozen gate.
