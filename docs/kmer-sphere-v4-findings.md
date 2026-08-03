# K-mer sphere v4 branch-identifiability findings

## Executive conclusion

V4 did **not** pass its preregistered held-out gates, so the biological panel
was not expanded.

The result sharpens the main conclusion from v3. A genuine minor strain does
produce many locally supported branches, and two-flank fragment linkage
preserves them well. However, locally strong linkage is still not a strain
identity test. The selected `F` configuration called every positive library
but also every major-only negative library.

Across five independent held-out libraries per condition and frontend, `F`
retained 59/60 standard-positive truth branches externally and 58/60
reference-free. Under the 1% error stress condition it retained 33/34 and
28/34. All four positive frontend/condition groups were called 5/5.

Specificity failed decisively. Standard major-only controls were called 5/5
by both frontends, with median 11.37 and 14.51 branch signatures per callable
Mb. Stress major-only controls were also called 5/5, with medians 4.03 and
26.12/Mb. The frozen maximum allowed rate was 0.50/Mb.

## Frozen design

The [preregistration](kmer-sphere-v4-preregistration.md) froze 12 development
and 12 held-out 2 kb truth windows, balanced over low, medium, and high
HDE06--HDE04 divergence. All earlier panels were excluded by 10 kb in both
genomes. Complete paired-end whole-genome libraries were the independent
units; branches and truth loci were nested observations.

| Condition | HDE06 | HDE04 | Error | Held-out libraries/frontend |
|---|---:|---:|---:|---:|
| Standard negative | 20x | 0x | 0.2% | 5 |
| Standard positive | 15x | 5x | 0.2% | 5 |
| Stress negative | 100x | 0x | 1.0% | 5 |
| Stress positive | 95x | 5x | 1.0% | 5 |

V4 replayed a full 2^4 factorial over one candidate-evidence table:
copy compatibility (`U`), two-flank fragment linkage (`F`), recurrent-error
consistency (`E`), and global co-abundance (`C`). Development selected one
configuration before held-out execution. Algorithm-facing read names were
opaque and contained no simulated strain prefix.

## Development selection and mechanism controls

The selected configuration was `F`, the feasible configuration with the
lowest worst negative rate. Selection should not be mistaken for absolute
validation:

| Configuration | Max negative branches/Mb | Negative calls | Pooled truth retention | Feasible |
|---|---:|---:|---:|---|
| Baseline | 89.42 | 12/12 | 0.933 | yes |
| F | 28.58 | 12/12 | 0.885 | yes |
| U | 15.92 | 12/12 | 0.779 | no |
| UFE | 2.86 | 4/12 | 0.462 | no |
| UFEC | 2.86 | 3/12 | 0.462 | no |

The available features traced a specificity--retention tradeoff rather than
finding a separating region. Adding `C` did not reduce branch rates. `UFE`
suppressed many negative branches but discarded more than half the
recoverable truth branches.

The development-only synthetic paralog was also informative. `F` called it
positive in both frontends, at 11.60 and 14.93 branches/Mb, with apparent
fractions 0.50 and 0.41. This is a within-genome copy structure, not a minor
strain. `UFE` rejected it externally and reduced it reference-free, but the
same filtering caused unacceptable truth loss.

## Held-out results

| Condition | Frontend | F calls | Median branches/Mb (range) | Truth retention | Apparent fraction |
|---|---|---:|---:|---:|---:|
| 20x/0x, 0.2% | External | 5/5 | 11.37 (10.89--11.84) | n/a | 0.530 |
| 20x/0x, 0.2% | Reference-free | 5/5 | 14.51 (13.68--18.24) | n/a | 0.408 |
| 15x/5x, 0.2% | External | 5/5 | 54.48 (53.19--54.80) | 59/60 | 0.342 |
| 15x/5x, 0.2% | Reference-free | 5/5 | 659.30 (653.10--663.93) | 58/60 | 0.333 |
| 100x/0x, 1% | External | 5/5 | 4.03 (3.32--6.40) | n/a | 0.061 |
| 100x/0x, 1% | Reference-free | 5/5 | 26.12 (20.02--27.38) | n/a | 0.429 |
| 95x/5x, 1% | External | 5/5 | 75.45 (74.25--77.63) | 33/34 | 0.089 |
| 95x/5x, 1% | Reference-free | 5/5 | 282.04 (273.01--297.73) | 28/34 | 0.122 |

The apparent fractions expose why local density is not enough. The true minor
fractions were 0.25 in the standard mixture and 0.05 in the stress mixture,
but `F` estimated approximately 0.33--0.34 and 0.089--0.122. Major-only
controls also produced coherent nonzero fractions. Off-path branches
therefore contaminate both presence and abundance inference.

## Frozen gate decision

Passed:

- coordinate-ceiling power: 1.000, threshold 0.75;
- standard-positive retention: 0.983 external and 0.967 reference-free;
- standard-positive and stress-positive calls: 5/5 in every group;
- peak RSS: 5.55 GB, below 16 GB.

Failed:

- both frontends called 5/5 standard-negative and 5/5 stress-negative
  libraries;
- maximum negative rates were 11.84 and 27.38/Mb, versus 0.50/Mb;
- median positive fraction errors were 0.062 and 0.079, versus 0.05;
- selected `F` did not fit a cross-locus abundance CV, so that gate could not
  pass.

Consequently `all_pass=false` and `expand_panel=false`.

## Interpretation and next experiment

The data support three statements:

1. sparse whole-genome reads can be projected into useful local k-mer graph
   neighbourhoods;
2. true strain differences are present in those local branches;
3. neither a branch, strong local fragment linkage, nor a locally coherent
   abundance is sufficient to identify a strain.

The next experiment should test **candidate-path projection**, not another
round of local hard-threshold tuning. Keep the current local branches as
candidate generation, then represent each paired fragment by its likelihood
under the major path, one candidate minor path, and an explicit
quality-aware error/repeat null. Link non-overlapping loci only when their
minor-path markers support one shared abundance and compatible haplotype.
Shared reads remain unassigned; only discriminative fragments contribute to
identity.

The development ablation should compare local branch evidence, quality-aware
error likelihood, copy/paralog state, cross-locus path phase, and the joint
model. Include matched major-only error controls, the synthetic paralog, and
a permutation that breaks cross-locus fragment/path membership while
preserving each locus's local density. The primary endpoint is the
sample-level positive-versus-null path likelihood over independent
whole-genome libraries. Retention remains a safeguard against a reject-all
solution.

After mechanism development, freeze new thresholds, new seeds, and new truth
windows for confirmation; v4 held-out data must not be reused as v5
confirmatory evidence.

## Reproducible artifacts

- Preregistration: `docs/kmer-sphere-v4-preregistration.md`
- Frozen panel: `results/kmer_sphere_v4_panel.json`
- Development: `results/kmer_sphere_v4_development.json` and
  `results/kmer_sphere_v4_development_candidates.json.gz`
- Locked selection: `results/kmer_sphere_v4_selection.json`
- Held-out: `results/kmer_sphere_v4_heldout.json` and
  `results/kmer_sphere_v4_heldout_candidates.json.gz`
- Summary and figure: `results/kmer_sphere_v4_summary.json`, `.png`, `.pdf`
- Code: `kmer_sphere_v4_validation.py`, `branch_identifiability.py`,
  `summarize_kmer_sphere_v4.py`
- Tests: `test_kmer_sphere_v4.py`, `test_branch_identifiability.py`,
  `test_summarize_kmer_sphere_v4.py`
