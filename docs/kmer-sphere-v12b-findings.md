# K-mer sphere V12b empirical caller validation findings

Completed: 2026-08-04. Preregistered and panel-frozen: 2026-08-03.

## Executive conclusion

V12b passed every frozen closed-panel gate. The unchanged
`sparse_o8_t8_c050` neighborhood caller detected all four biological units in
all 12 empirical 1.0x libraries and all 12 empirical 0.5x libraries. It made
zero absent-label calls in 40 opportunities: the opposite neighborhood in 36
positive libraries plus both neighborhoods in the DSM and outside-both
controls. The numeric production scanner and independent V11 string oracle
agreed on every one of 9,462 library-by-anchor counts and every call.

The next *closed-panel* stage is authorized. Terminal-strain identity and
open-world absence remain unauthorized.

![V12b empirical validation](../results/kmer_sphere_v12b_validation.png)

The figure shows every technical downsampling result rather than an inferential
confidence interval. There are two biological units per neighborhood and three
technical downsamplings per unit/depth. Open points are expected-label misses;
crosses are negative-control evidence. Dashed lines are the frozen caller
thresholds.

## What was tested

The biological panel was fixed from V12a and V12a3 before V12b reads or caller
outcomes were inspected:

| Neighborhood/role | Strain | Run | Assembly | Provenance |
|---|---|---|---|---|
| HDE04 | F3-7 | `SRR22121255` | `GCF_026095215.1` | exact BioSample, low V11 margin |
| HDE04 | SGI.055 | `SRR31382218` | `GCF_050314935.1` | exact BioSample, high V11 margin |
| HDE06 | Y7FG | `SRR9729124` | `GCF_016803185.1` | strain alias, V12a3 identity-audited |
| HDE06 | Y7XP | `SRR9729120` | `GCF_016803255.1` | strain alias, V12a3 identity-audited |
| background | DSM 18205 | `SRR15171190` | `GCF_025151535.1` | exact BioSample |
| outside both | Ind63-37 | `SRR22121293` | `GCF_026015505.1` | exact BioSample, V12a3 identity-audited |

Each positive unit was independently downsampled at 1.0x, 0.5x and exploratory
0.25x, with three technical replicates per depth. Real DSM reads filled each
positive library to approximately 10x. DSM-only and outside-both controls were
sampled once at 10x, producing 38 materialized paired FASTQ libraries.

This is a direct test of the local-branch hypothesis: shared whole-genome reads
may remain unassigned in the DSM-like background; presence is asserted only
when exact phased evidence is spread across enough frozen local-branch anchors.

## Provenance and pipeline reconciliation

- ENA returned exactly 6/6 frozen run accessions. All 12 source FASTQ files
  matched frozen byte counts and MD5 values.
- The source streams contained 31,799,927 paired records and 9,609,883,962
  sequence bases. Every ENA pair/base count reconciled and mate-name discordance
  was zero.
- Deterministic sampling selected 4,349,758 pair events. Exactly 4,349,758 were
  written and re-parsed from the 38 materialized libraries.
- All 76 materialized gzip files have recorded SHA256 digests. Component
  coverage ranged from 0.249988x to 10.000027x around the requested targets.
- The numeric scanner supports empirical variable read lengths without changing
  marker or caller semantics. Its 249-count vector, evidence metrics and calls
  matched the independently decoded Aho--Corasick oracle in all 38 libraries.

## Frozen gate results

| Gate | Required | Observed | Result |
|---|---:|---:|---|
| Source and materialization reconciliation | all | 6/6 sources; 38/38 libraries | pass |
| Parsed materialized totals | all | 38/38 | pass |
| Numeric versus independent oracle | exact | 9,462/9,462 anchor counts | pass |
| 1.0x sensitivity per biological unit | 3/3 | 3/3 for all 4 units | pass |
| 0.5x sensitivity per biological unit | at least 2/3 | 3/3 for all 4 units | pass |
| Absent-label calls | 0 | 0/40 | pass |
| Open-world claim | never authorized | false | preserved |

## Sensitivity and empirical band breadth

Ranges below are the three technical downsamplings. “Occupied” is the number of
local-branch anchors with a phased fragment; “mass” is total phased fragments.

| Unit | Depth | Calls | Occupied anchors | Phased mass |
|---|---:|---:|---:|---:|
| HDE04 F3-7 | 1.0x | 3/3 | 25–32 | 29–41 |
| HDE04 F3-7 | 0.5x | 3/3 | 12–15 | 16–17 |
| HDE04 F3-7 | 0.25x | 2/3 | 5–10 | 5–10 |
| HDE04 SGI.055 | 1.0x | 3/3 | 30–37 | 35–47 |
| HDE04 SGI.055 | 0.5x | 3/3 | 17–21 | 20–27 |
| HDE04 SGI.055 | 0.25x | 3/3 | 10–14 | 10–15 |
| HDE06 Y7XP | 1.0x | 3/3 | 38–46 | 48–53 |
| HDE06 Y7XP | 0.5x | 3/3 | 22–26 | 22–28 |
| HDE06 Y7XP | 0.25x | 3/3 | 10–14 | 12–15 |
| HDE06 Y7FG | 1.0x | 3/3 | 36–50 | 44–63 |
| HDE06 Y7FG | 0.5x | 3/3 | 25–27 | 28–31 |
| HDE06 Y7FG | 0.25x | 3/3 | 9–13 | 10–14 |

Breadth and mass increased strongly with depth. HDE06 generally occupied more
frozen anchors than HDE04 at the same nominal coverage, so a single universal
coverage limit should not be inferred from these four units. The low-margin
F3-7 unit was the weakest as intended, yet still cleared all 0.5x and 1.0x
replicates.

Evidence was distributed rather than dominated by one anchor. Across positive
libraries, maximum single-anchor fraction was at most 0.20, well below the
frozen 0.50 ceiling, and typically decreased with depth. Thus breadth/mass—not
concentration—controlled the observed low-depth boundary.

The occupied-anchor bandwidth CV needs careful interpretation. At the sparsest
depth it can equal zero because every *occupied* anchor has exactly one
fragment; unoccupied anchors are excluded. A zero CV therefore means uniform
support among observed anchors, not a wide or complete band. Occupied-anchor
count, effective-anchor count and genomic/path-coordinate coverage should be
reported alongside CV.

## Error attribution and the 0.25x boundary

Only `pos_HDE04_F3-7_c025_r2` missed its expected label. It contained five
occupied HDE04 anchors and five phased fragments, failing both frozen minima of
eight. Its maximum single-anchor fraction was 0.20, so the concentration gate
did not fail. The other F3-7 0.25x replicates each had ten occupied anchors and
ten phased fragments and called successfully.

This is an interpretable sampling-boundary result: when local-branch reads are
very sparse, stochastic downsampling can fragment a valid band below both its
breadth and mass thresholds even though the few remaining reads are not
pathologically concentrated. It supports treating 0.25x as a probabilistic
failure surface rather than a calibrated detection limit.

Both pure controls had exactly zero occupied anchors and zero phased fragments
for HDE04 and HDE06. No positive library called the opposite neighborhood.
Within this panel, errors therefore came from loss of local evidence, not
misassignment of shared whole-genome reads.

## Interpretation

V12b is strong evidence for the project's central local-branch formulation.
The caller does not need to distinguish every read from closely related strains.
It ignores the large shared background and asks whether sufficiently broad,
phased evidence traverses a predefined discriminatory branch. Empirical reads
from four isolates behaved as predicted, including real sequencing errors,
instrument differences and variable read lengths.

It is not yet an abundance estimator. Coverage was set from raw bases and linked
assembly length, while marker recovery varies by genome, library and signature
breadth. It is also not a terminal-strain caller: HDE04/HDE06 are frozen local
neighborhood labels, and two HDE06 units retain strain-alias rather than exact
BioSample provenance.

## Limitations

- Biological sample size is two units per neighborhood; the three replicates
  are technical downsamplings, not independent isolates.
- The mixtures are computational combinations of independently prepared
  isolate libraries. They do not model extraction competition, wet-lab mixing,
  index hopping or community-dependent library bias.
- Instruments and studies differ by unit and cannot be randomized post hoc.
- Specificity covers one exact DSM background, one outside-both isolate and the
  opposite neighborhood. It does not cover the open microbial world.
- Exact signatures can lose sensitivity under unobserved within-neighborhood
  variation; V12b does not calibrate a universal limit of detection.

## Recommended next stage

1. Freeze V12b as an external validation result; do not tune its signatures or
   thresholds.
2. Run a V13 specificity/titration panel with more empirical near-neighbor and
   outside-neighborhood isolates, multiple community backgrounds and true
   biological replicates. Include a wet-lab mock community if feasible.
3. Develop a separate confidence layer on new development data using occupied
   anchors, phased mass, effective anchors and concentration. Calibrate
   detection probability by biological unit; do not treat technical replicates
   as biological `n`.
4. Add path-coordinate band diagnostics: fraction of the frozen branch covered,
   longest internal gap, density before/within/after the branch and a
   pre/post-branch density ratio. These are closer to the proposed “band width”
   idea than CV among occupied anchors.
5. Challenge alias provenance with exact linked HDE06 BioSamples when public or
   newly generated reads become available, while retaining the current alias
   results as a separate stratum.

## Reproducible artifacts

- Preregistration: `docs/kmer-sphere-v12b-preregistration.md`
- Frozen panel: `results/kmer_sphere_v12b_panel.json`
- Raw ENA snapshot: `results/kmer_sphere_v12b_ena_raw.json.gz`
- Materialization audit: `results/kmer_sphere_v12b_materialization.json`
- Full machine-readable result: `results/kmer_sphere_v12b_validation.json`
- Figure: `results/kmer_sphere_v12b_validation.png` and `.pdf`
- Implementation: `kmer_sphere_v12b_empirical_validation.py`
- Tests: `test_kmer_sphere_v12b_empirical_validation.py`

