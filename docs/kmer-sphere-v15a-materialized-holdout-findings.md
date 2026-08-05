# K-mer sphere V15a materialized genome-holdout findings

## Executive conclusion

V15a passed every frozen gate.  The V14 leakage-free neighborhood caller
survived transport from Poisson-thinned evidence to 17,722,042 explicitly
generated paired reads written as 136 gzip FASTQ libraries.  Manifest-oracle
and disk-reparsed FASTQ paths agreed on every pair total, every fold-specific
anchor count, every band metric and every call.  A second read-only scan of all
FASTQs again reproduced every count.

The biological interpretation is slightly more conservative than the V14 point
estimate.  All selected held-out genomes were detected in both new seeds at
0.5x in clean and 10x opposite-neighborhood contexts.  At 0.25x, materialized
FASTQ behavior remained stochastic: HDE04 seed sensitivity was 7/8 clean and
6/8 challenged; HDE06 was 5/8 in each context.  Thus 0.5x is the defensible
fully materialized operating point for this sentinel panel, while 0.25x remains
a transition region rather than a guaranteed limit of detection.

## Frozen design and claim boundary

The [preregistration](kmer-sphere-v15a-materialized-holdout-preregistration.md)
and 136-library contract were frozen before V15a FASTQ or manifest generation.
The panel contained:

- all four non-reference HDE06 V14 holdouts;
- four outcome-stratified HDE04 holdouts spanning the hardest, typical, close-
  neighbor and distinct-submitter strata; and
- the four closest V14 strict-negative holdouts.

Each positive genome crossed target depth 0, 0.1, 0.25 and 0.5x with an
outside-both background or a 10x opposite-neighborhood reference.  Every cell
had two new FASTQ seeds.  Strict negatives were tested alone at 10x with two
seeds.  The genome was the biological unit; seeds were nested technical
replicates.

The V15a test accession remained excluded from its immutable V14 fold signature.
The leakage audit found 0 violations.  The signatures and locked
`sparse_o8_t8_c050` rule were not rebuilt or tuned.

Selection used V14 outcomes deliberately to include difficult and typical
sentinels.  V15a is therefore an implementation/transport audit and stress
confirmation, not an additional independent biological performance cohort.

## Materialized FASTQ path

Each library used uniform valid contig starts, fixed 350 bp fragments, PE150
mates and 0.2% independent substitutions.  Coverage determined exact component
pair counts before generation.  For every pair, the materializer:

1. recorded source accession, contig, start and read hashes in a gzip manifest;
2. scanned the mutated pair in memory for phased two-island anchor support;
3. wrote synchronized R1/R2 gzip FASTQs with fixed `I` qualities; and
4. reopened the files, checked pair IDs and lengths, and rescanned in batches.

Four interleaved execution shards preserved the frozen run-order indices and
independent per-library seeds.  They produced 412 ignored/rebuildable data files
occupying 3.4 GB.  Tracked results record SHA-256 and byte counts for all R1, R2
and manifest artifacts.

## Exact transport results

| Endpoint | Result |
|---|---:|
| Frozen libraries completed | 136/136 |
| Materialized paired reads | 17,722,042 |
| Manifest/FASTQ pair-count mismatches | 0 |
| Libraries with any anchor-count mismatch | 0 |
| Libraries with any band-metric mismatch | 0 |
| Libraries with a call mismatch | 0 |
| Missing artifact checksums | 0 |
| Read-only second-scan count mismatches | 0/136 |
| Scanner peak RSS in read-only audit | 0.444 GB |

These results close the V14 concern that Poisson thinning might conceal a FASTQ
serialization, pairing or scanner-transport defect.  They do not imply that a
Poisson draw and an independent fixed-count whole-genome draw should have
identical numerical counts.

## V14-to-V15a call transport

Before V15a generation, every selected V14 genome/context/depth cell was frozen
as `robust_call` (3/3 V14 seeds), `robust_abstain` (0/3) or `boundary` (1/3 or
2/3).  Boundary cells were excluded from the primary concordance gate.

V15a agreed with 102/106 robust-class library predictions, or 96.2%, exceeding
the frozen 90% gate.  All four disagreements occurred at 0.25x and were
abstentions in cells classified as V14 robust calls:

- both clean 1A8_2 seeds had only four and seven occupied HDE06 anchors;
- one clean Indica seed had seven occupied HDE04 anchors; and
- one challenged Ncuspy 516 seed had three occupied HDE04 anchors.

The caller requires eight occupied anchors and eight phased fragments.  These
are therefore transparent sparse-sampling misses immediately below the locked
threshold, not concentrated false loci or cross-neighborhood assignments.  The
two 1A8_2 misses are particularly informative: a V14 3/3 result at one boundary
cell was insufficient to establish that cell as biologically stable.

## Sensitivity and specificity

Genome-level detection in V15a requires both of two FASTQ seeds to call.

| Label/context | 0.1x | 0.25x seed calls | 0.25x genomes 2/2 | 0.5x |
|---|---:|---:|---:|---:|
| HDE04 + outside background | 0/8 | 7/8 | 3/4 | 4/4 genomes, 8/8 seeds |
| HDE04 + 10x HDE06 | 0/8 | 6/8 | 2/4 | 4/4 genomes, 8/8 seeds |
| HDE06 + outside background | 0/8 | 5/8 | 2/4 | 4/4 genomes, 8/8 seeds |
| HDE06 + 10x HDE04 | 0/8 | 5/8 | 1/4 | 4/4 genomes, 8/8 seeds |

All zero-target and specificity controls passed:

- 0 target-label calls in 32 zero-target positive-fold libraries;
- the 10x opposite-neighborhood reference called in all 64 relevant libraries;
- 0 calls of either label across eight strict-negative libraries from four
  held-out genomes; and
- 0 marker/call transport mismatches that could hide a false result.

The strict-negative denominator is small and selected, so zero observed calls
does not estimate a population false-positive rate of zero.

## Band density and width

The selected-subset median effective-band fractions tracked V14 closely.  The
maximum absolute V14/V15a median difference across 16 label/context/depth cells
was below 0.04.

| Label/context | V14 / V15a at 0.1x | V14 / V15a at 0.25x | V14 / V15a at 0.5x |
|---|---:|---:|---:|
| HDE04 + outside | 0.037 / 0.022 | 0.103 / 0.100 | 0.163 / 0.158 |
| HDE04 + 10x HDE06 | 0.042 / 0.037 | 0.097 / 0.098 | 0.172 / 0.175 |
| HDE06 + outside | 0.045 / 0.049 | 0.109 / 0.107 | 0.182 / 0.172 |
| HDE06 + 10x HDE04 | 0.046 / 0.034 | 0.086 / 0.118 | 0.202 / 0.181 |

This confirms that the projected local-branch band is not an artifact of the
thinned implementation.  As target coverage rises, evidence spreads over more
independent anchors in real FASTQ records.  At 0.25x the band often lies close
to the eight-anchor decision surface, explaining why new stochastic draws can
move between call and abstention without any identity confusion.

## Frozen gate decision

All gates passed:

- 0 leakage violations;
- 136/136 libraries and all artifact checksums complete;
- exact pair, anchor, metric and call transport;
- 102/106 robust V14 predictions concordant, threshold 90%;
- 4/4 genomes per label/context detected in both seeds at 0.5x;
- 0 zero-target calls, opposite-reference misses or strict-negative calls;
- 0 mismatches in a complete second disk scan; and
- scanner peak RSS 0.444 GB, below 16 GB.

`advance_to_flank_aware_v15b=true`.  This authorizes a separately frozen V15b
experiment; it does not authorize terminal-strain or open-world claims.

## Recommended V15b focus

V15b should target the 0.25x decision surface rather than relaxing the locked
eight-anchor rule.  Training-only shared flanks can measure before/branch/after
density, continuity and mass balance.  The key test is whether these features
distinguish a genuinely traversed but sparsely sampled branch from isolated
marker events while preserving:

- zero target-depth abstention;
- strict-negative abstention;
- opposite-neighborhood separation; and
- rejection of one- or two-locus concentrated controls.

Development and held-out genomes/seeds must be separated before choosing any
flank-aware aggregation.  V15a outcomes should be evaluation data, not a tuning
set for the next rule.

## Reproducible artifacts

- Preregistration: `docs/kmer-sphere-v15a-materialized-holdout-preregistration.md`
- Frozen contract: `results/kmer_sphere_v15a_materialized_holdout_contract.json`
- Complete result: `results/kmer_sphere_v15a_materialized_holdout_validation.json`
- Read-only resource/count audit:
  `results/kmer_sphere_v15a_materialized_resource_audit.json`
- Summary figure: `results/kmer_sphere_v15a_materialized_holdout_summary.png`
- Code: `kmer_sphere_v15a_materialized_holdout.py`
- Tests: `test_kmer_sphere_v15a_materialized_holdout.py`
