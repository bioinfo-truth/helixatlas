# K-mer sphere v8 neighborhood-labelled whole-genome read preregistration

Status: frozen on 2026-08-02 after rebuilding v7 edge signatures and the
metadata-only library schedule, and before any v8 library was simulated or
called.

## Question and decision

V7 established coordinate-level identity anchors for a five-member HDE06
neighborhood and a 46-member HDE04 neighborhood. V8 asks:

> Can exact, multi-island fragment phase recover those neighborhood labels
> from complete ungrouped whole-genome paired-read libraries across different
> member genomes, abundance, sequencing error, and hard negative backgrounds?

Only `HDE06-neighborhood` and `HDE04-neighborhood` are permissible biological
interpretations. The implementation uses the short internal labels `HDE06`
and `HDE04` in machine artifacts, but never asserts terminal strain identity.

## Independent units and blocking

The independent evaluation unit is a complete simulated library. Reads,
fragments, markers, islands, and anchors are nested measurements. Distinct
member assemblies and submitter cohorts provide biological breadth; multiple
technical seeds for controls do not create new biological replicates.

Positive representatives were chosen before read simulation:

- all five HDE06-neighborhood members, covering four submitter cohorts;
- 14 HDE04-neighborhood members, consisting of one deterministic high-quality
  representative per submitter plus the target, nearest, and boundary members
  when not already selected. They span all 13 neighborhood submitter cohorts.

Representative choice uses only frozen metadata, CheckM quality, contig count,
and v7 sketch distance. It does not use v8 calls.

## Frozen read signatures

Only the 141 HDE06 and 108 HDE04 anchors surviving v7 are eligible. Their
150 bp target sequences were rescanned across the frozen 292-genome panel
before library generation. A signature 31-mer must reproduce every v7 rule:

- target-single-copy;
- exactly single-copy in at least 80% of core-quality neighborhood members;
- supported by at least three submitter cohorts;
- absent from every core-quality genome outside the neighborhood; and
- absent from every presence-only outside genome when observed.

After merging overlapping marker k-mers and retaining islands with at least
three markers, all 141 HDE06 anchors and all 108 HDE04 anchors still contain at
least two islands. The frozen signatures contain 6,101 and 4,452 marker
occurrences respectively.

## Whole-genome paired-fragment simulator

Libraries model uniformly sampled 150 bp paired reads with a fixed 350 bp
insert. Total genomic coverage is 10x. Rather than materializing millions of
uninformative FASTQ records, the simulator uses exact Poisson thinning:

1. map frozen marker occurrences in every source genome;
2. enumerate fragment start positions whose two read ends jointly cover exact
   markers from at least two islands of one anchor;
3. reduce each start's contribution by the probability that sequencing error
   leaves qualifying 31-mers intact; and
4. Poisson-sample informative fragment counts from the complete uniform
   whole-genome fragment process.

All uninformative fragments remain in the recorded library total but are not
materialized because the frozen caller ignores them. This is distributionally
equivalent for this exact phased-marker caller; it is not a generated FASTQ
benchmark and will be described as such.

## Frozen caller

A fragment supports an anchor only when its paired reads jointly retain exact
markers from at least two distinct islands. One fragment contributes at most
once to one anchor. An anchor is supported by at least two independent phased
fragments. A library calls a neighborhood only when at least three independent
anchors pass.

No abundance, coordinate, source accession, or truth label enters the caller.
Median positive-anchor support and its coefficient of variation are reported
as density/band-width diagnostics, not calibrated abundance estimates.

## Frozen library panel

The schedule contains 102 libraries in seeded randomized run order.

### Cross-member positives

Each of the 19 selected representatives is mixed with the complete DSM 18205
background (`GCF_025151535.1`), which lies outside both neighborhoods:

| Condition | Neighborhood member | Background | Substitution error | Libraries |
|---|---:|---:|---:|---:|
| Standard | 3x | 7x | 0.2% | 19 |
| Low abundance | 0.5x | 9.5x | 0.2% | 19 |
| High error | 3x | 7x | 1.0% | 19 |

### Dual positives

Six libraries contain HDE04 at 1.5x, HDE06 at 1.5x, and the background at 7x:
three at 0.2% error and three at 1.0% error. Both labels are expected.

### Hard negatives and cross-neighborhood controls

- five independently seeded background-only libraries;
- ten closest-outside genomes across the two frozen neighborhood boundaries;
- four closest-outside high-error libraries;
- all five low-completeness presence-only genomes;
- three mixtures of five outside genomes at 2x each;
- six one-anchor phased spikes containing 20 supporting fragments at exactly
  one locus; and
- six three-anchor unphased spikes with preserved marginal island support but
  no fragment joining two islands.

An outside genome that belongs to the opposite neighborhood is truth-positive
for that opposite label and negative only for the absent label.

## Frozen gates

Every gate is evaluated at library level:

1. standard 3x sensitivity at least 90% for each neighborhood;
2. low-abundance 0.5x sensitivity at least 70% for each neighborhood;
3. high-error 3x sensitivity at least 80% for each neighborhood;
4. at least one standard call from every represented positive submitter cohort;
5. zero false calls for each label across every library where that label is
   absent;
6. both labels called in at least five of six dual-positive libraries;
7. zero calls in all one-anchor phased and three-anchor unphased controls; and
8. complete execution with peak RSS below 16 GB.

V8 advances to a materialized FASTQ/full-caller implementation only if every
gate passes. Thresholds, signatures, representatives, controls, and seeds
cannot change after results are opened.

## Required artifacts

- frozen signature and randomized 102-library panel;
- per-assembly phased-start profiles for reproducibility;
- per-library truth, calls, anchor support, density/band-width summaries, and
  total fragment counts;
- machine-readable gates and resource audit;
- tests for phase mass, error monotonicity, deterministic seeds, library truth,
  one-locus and unphased abstention, source blocking, and artifact locks;
- findings report distinguishing Poisson-thinned feasibility from a
  materialized read pipeline.
