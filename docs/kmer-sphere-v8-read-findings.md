# K-mer sphere v8 neighborhood-labelled read feasibility findings

## Executive conclusion

V8 did not pass its complete frozen gate set, so a materialized FASTQ/full
caller implementation should not yet begin. The failure was narrow: HDE04
low-abundance sensitivity at 0.5x was 7/14 libraries, or 50%, below the frozen
70% threshold.

Every other biological and specificity gate passed:

- standard 3x sensitivity was 14/14 for HDE04 and 5/5 for HDE06;
- high-error 3x sensitivity was 14/14 and 5/5 at 1% substitutions;
- HDE06 low-abundance sensitivity was 4/5, or 80%;
- all six dual-positive libraries called both neighborhoods;
- every one of 13 HDE04 and four HDE06 submitter cohorts produced a standard
  positive call;
- HDE04 produced zero false calls in 47 absent-label libraries;
- HDE06 produced zero false calls in 78 absent-label libraries; and
- all 12 one-anchor phased and three-anchor unphased controls abstained.

The result supports neighborhood-labelled detection at 3x, including high
sequencing error, while identifying sparse evidence aggregation—not identity
specificity—as the remaining 0.5x bottleneck.

## Frozen design

The [preregistration](kmer-sphere-v8-read-preregistration.md) and 102-library
schedule were frozen before any library output was generated. The independent
evaluation unit was a complete library, not a read, marker, island, or anchor.

V8 rebuilt read signatures from the 141 HDE06 and 108 HDE04 anchors surviving
v7. Rescanning the complete 292-genome panel retained 6,101 HDE06 and 4,452
HDE04 marker occurrences across all 249 anchors. Every marker reproduced the
v7 copy, neighborhood-prevalence, submitter-support, and outside-panel rules.

Positive biological breadth came from all five HDE06-neighborhood genomes and
14 HDE04-neighborhood representatives spanning all 13 submitter cohorts.
DSM 18205, outside both neighborhoods, supplied a common whole-genome
background.

## Paired-fragment model and caller

The simulator modeled uniformly sampled 150 bp paired reads, a fixed 350 bp
insert, and 10x total genomic coverage. It used exact Poisson thinning: only
fragments whose reads could retain markers from two islands of one anchor were
sampled explicitly. Uninformative fragments remained in the total library
mass. This is distributionally equivalent for the frozen exact-marker caller,
but it is not a materialized FASTQ benchmark.

An anchor required at least two independent phased fragments. A neighborhood
call required at least three such anchors. One-anchor spikes therefore tested
the across-locus rule, while three-anchor unphased spikes tested the within-
fragment phase rule.

## Frozen gate results

| Endpoint | HDE04 | HDE06 | Frozen gate |
|---|---:|---:|---:|
| Standard, 3x member + 7x background, 0.2% error | 14/14 (100%) | 5/5 (100%) | at least 90% |
| Low abundance, 0.5x member + 9.5x background | 7/14 (50%), **fail** | 4/5 (80%), pass | at least 70% |
| High error, 3x member + 7x background, 1% error | 14/14 (100%) | 5/5 (100%) | at least 80% |
| Submitter cohorts with a standard call | 13/13 | 4/4 | all |
| False calls when label absent | 0/47 | 0/78 | zero |

All six dual-positive libraries returned both labels, exceeding the required
five. All background-only, outside-mixture, low-completeness, and absent-label
nearest-neighbor tests remained negative for the absent neighborhood. All 12
mechanism controls abstained.

Consequently `all_pass=false` and
`advance_to_full_read_implementation=false`.

## What failed at 0.5x

The failed low-abundance libraries contained distributed evidence rather than
no evidence. Failed HDE04 libraries had phased fragments at 14--31 distinct
anchors and 15--33 phased fragments in total. However, only one or two anchors
received the frozen minimum of two fragments, so they could not satisfy the
three-anchor sample rule. The one failed HDE06 library was even clearer: 39
anchors had a phased fragment and 41 phased fragments were observed, but only
two anchors received two fragments.

At 0.5x, requiring replication twice within the same locus discards many
single-fragment observations spread across independent loci. This is a sparse-
sampling problem. It is not evidence that the v7 neighborhood signatures are
wrong, and it is not permission to relax the threshold after inspection.

The positive-anchor band-width CV did not supply a simple rescue: its values
were primarily driven by Poisson sampling among counts of one and two. It
remains a useful dispersion diagnostic but is not calibrated abundance.

## Interpretation

V8 confirms three important points:

1. local, multi-island fragment phase transfers from target coordinates to
   multiple genomes across each neighborhood;
2. the v7 scope correction eliminated the terminal-strain false-positive
   problem—no absent neighborhood was called; and
3. low abundance needs evidence pooling across loci rather than demanding
   repeated reads at every locus.

This matches the project's geometric intuition. At low coverage, individual
read points remain sparse, but many lie on different parts of the same frozen
neighborhood edge. The next model should combine that distributed support
without pretending the points form a naturally dense global cloud.

## Decision and next experiment

Do not yet build the full FASTQ caller. First run a separately frozen v8b
sparse-evidence aggregation audit on the same immutable library outcomes. It
should compare, without changing identity signatures:

1. the current `2 fragments × 3 anchors` rule;
2. a distinct-anchor occupancy rule that counts one phased fragment across
   many independent anchors;
3. a Poisson or beta-binomial likelihood using total phased fragments,
   callable-anchor opportunity, and across-anchor dispersion; and
4. an explicit one-locus concentration penalty so the one-anchor spike still
   abstains.

Development and held-out seeds must be separated before choosing the
aggregation rule. Hard negatives, unphased controls, source-cohort coverage,
and the zero-false-call requirement remain mandatory. Only a held-out pass
should authorize materialized FASTQ generation.

## Reproducible artifacts

- Frozen design: `docs/kmer-sphere-v8-read-preregistration.md`
- Frozen signatures and library schedule:
  `results/kmer_sphere_v8_read_panel.json`
- Complete validation, assembly profiles, and library outcomes:
  `results/kmer_sphere_v8_read_validation.json`
- Figure: `results/kmer_sphere_v8_read_summary.png`
- Code: `kmer_sphere_v8_read_validation.py`
- Tests: `test_kmer_sphere_v8_read_validation.py`

The formal run profiled 30 assemblies and evaluated 102 libraries in 9.5
seconds with 0.53 GB peak RSS. Panel and result artifacts are checksum-locked,
and the same frozen run reproduces the gate decision.
