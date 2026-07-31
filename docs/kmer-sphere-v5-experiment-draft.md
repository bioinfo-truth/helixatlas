# K-mer sphere v5 phased-branch proof experiment (draft)

Status: mechanism-driven draft. This is not a frozen preregistration and must
not be treated as confirmatory until the development panel, thresholds, and
checksums have been locked.

## Decision question

Can multi-site fragment phasing plus path-level copy localization distinguish
a genuine low-abundance strain branch from sequencing-error and paralog
branches without using the minor-strain reference?

The experiment tests a narrower claim than “similar reads form a visible
cluster.” A strain is considered supported only when several independent
local branches carry internally phased haplotypes and agree at the sample
level. Shared reads before and after a branch are localization evidence, not
strain-identifying evidence.

## Mechanistic hypotheses

- **H1, phased haplotype:** a real minor strain produces at least two
  non-adjacent alternate sites supported together by the same independent
  fragments. Random sequencing errors can create locally supported edges,
  but rarely reproduce the same multi-site haplotype on several molecules.
- **H2, path-level copy localization:** a real single-copy locus has a
  coherent placement for both flanks and the intervening path. Marker-level
  uniqueness alone is insufficient; a mutated paralog may borrow unique
  markers from an otherwise repeated neighbourhood.
- **H3, sample-level recurrence:** at least three non-overlapping,
  copy-localized phased branches should support a compatible minor fraction.
  Co-abundance is corroborating evidence only after H1 and H2 pass; abundance
  alone is not proof of a strain.
- **H4, branch mass conservation:** fragment density immediately before the
  split should approximately equal the summed density of the two paths and
  the density after rejoining. The minor-path fraction estimated near the
  left and right sides should agree. This turns “band width” into a local
  conservation measurement rather than treating visual thickness as a
  cluster label.

## Candidate evidence

Keep the v4 whole-genome grouping and local graph discovery fixed for the
first development pass. Deterministically regenerate each library and rescan
only the frozen candidate markers, recording:

- the fragment-by-variant-site support matrix;
- mate, orientation, and molecule start-bin diversity;
- distances between phased alternate sites;
- fragment-density traces over both paths and fixed-length shared flanks,
  including effective band width and left/right mass-balance residuals;
- a one-strain error likelihood and a two-haplotype likelihood;
- placement multiplicity for the complete left-flank/path/right-flank
  sequence, not only two individual 21-mers;
- evaluation-only source provenance in synthetic controls.

This separates a change in evidence interpretation from a change in candidate
generation. A later confirmatory split must use fresh libraries and rerun the
complete pipeline.

## Factorial development test

Evaluate four binary modules on one frozen candidate table:

- **P — multi-site phasing:** require at least two alternate sites separated
  by at least 20 bp, jointly supported by at least four independent fragments,
  with both mates or both read orientations represented across the locus.
- **G — path-level copy localization:** require one coherent placement of the
  full branch context in the external frontend, or one dominant
  neighbourhood assignment with a frozen ambiguity margin in the
  reference-free frontend.
- **L — error-versus-haplotype likelihood:** require a frozen likelihood-ratio
  threshold using the simulated error rate or per-base quality values. Fit or
  select the threshold on development negatives only.
- **B — local band conservation:** require compatible minor-path fractions on
  the two sides of the branch and a frozen bound on the residual between
  shared-flank density and the summed two-path density. Record effective band
  width separately from density so a long, thin branch is not equated with a
  short, thick one.

All sixteen `P/G/L/B` configurations are evaluated. After locus filtering,
every sample call requires at least three non-overlapping loci with a
compatible minor fraction; this requirement is common to every configuration
rather than optional. Selection must therefore never choose a configuration
for which the abundance-coherence gate is undefined.

## Libraries and controls

Use complete paired-end whole-genome libraries as independent replicates.
Development and held-out seeds, genomic windows, and synthetic challenge
instances must be disjoint.

Core conditions:

| Role | Major | Minor | Error |
|---|---:|---:|---:|
| Standard negative | 20x | 0x | 0.2% |
| Standard positive | 15x | 5x | 0.2% |
| Stress negative | 100x | 0x | 1.0% |
| Stress positive | 95x | 5x | 1.0% |

Mechanism controls:

- a major-only assembly with a new 2 kb, 2%-divergent paralog;
- a major-only library with clustered context-dependent errors;
- a positive-derived control in which alternate alleles are independently
  permuted among fragments at each site, destroying their joint
  within-fragment haplotype while preserving marginal site and k-mer counts;
- a positive library in which abundance is deliberately heterogeneous across
  loci, testing whether sample-level coherence abstains appropriately.

Use at least three development and five held-out libraries per core
condition. Treat the library—not a read, candidate, or locus—as the
independent unit.

## Frozen success criteria

Before inspecting held-out output, require both frontends to satisfy:

- zero sample calls in every standard-negative, stress-negative, paralog, and
  clustered-error held-out library;
- no more than 0.50 false deduplicated branches per callable Mb in every
  negative library;
- at least four of five standard-positive and three of five stress-positive
  sample calls;
- at least 90% external and 80% reference-free retention of
  coordinate-ceiling-positive standard branches;
- median absolute minor-fraction error no greater than 0.05 and median
  across-locus abundance CV no greater than 0.35;
- no positive call in the phasing-destroyed control;
- peak RSS below 16 GB.

Failure of specificity with **P** indicates that repeated errors already form
multi-site haplotypes. Failure with **G** implicates unresolved graph
multiplicity. Passing **P+G** but failing the clustered-error control motivates
an explicit sequencing-error model. Passing all locus-level controls while
failing sample specificity means that the recurrence/co-abundance rule, not
the local branch representation, is the remaining bottleneck.

## Recommended order

1. Completed in v4: add evaluation-only source/duplicate provenance to the
   two existing synthetic-paralog candidate tables.
2. Add fragment-by-site, density-trace, likelihood, and path-placement
   annotations, then replay `P/G/L/B` on deterministic v4 development reads
   as an exploratory mechanism screen.
3. Freeze thresholds, controls, new windows, seeds, and checksums.
4. Run one untouched five-replicate held-out matrix.
