# V23 noisy placement + Plan A commit-threshold unification — findings

Runner: `kmer_sphere_v23_noisy.py`
Result: `results/kmer_sphere_v23_noisy.json`
Amendment: `docs/v23-minimum-hypothesis-inference-preregistration-amendment.md`
Status: revealed-development, `qualification_claimed: false`.

## What was done

1. Added the quality-weighted **soft placement posterior** to
   `helixatlas_path/placement_posterior.py` (`soft_placement_posterior`,
   `soft_fragment_placement_posterior`), and made `decide_placement` commit on
   **posterior probability mass ≥ 0.95** only (Plan A); Bayes factor is now an
   informational field, not a commit criterion.
2. Materialized actual noisy reads (base errors at the Phred-implied rate) and
   measured the soft posterior empirically.

## Empirical confirmation

**Copy level** (fragment with R1 in the repeat, R2 straddling the junction with
F bp of unique flank): posterior probability mass ≥ 0.95 commits **iff
`flank exposure × Phred quality ≥ ~13`**. Measured transitions: F=1 commits at
Q≥14; F=5 commits at Q≥10 — matching the analytical `F×Q ≥ 13`.

**Coordinate level**: there is **no** read-level 1-base-shift ambiguity. A full
100 bp read shifted by 1 bp misaligns all 100 bases, so the correct offset's
mass is ≈ 1.0 at every quality. The earlier "coordinate-level divergence at
Q∈[14,16]" in the targeted-tests findings was an artifact of a wrong 1-base-shift
model (k-mer-level, not read-level) and is retracted.

## Plan A unification (owner-confirmed)

All commit thresholds are now **posterior probability mass ≥ 0.95**:

- placement: top placement mass ≥ 0.95;
- junction (G4): log-likelihood ratio ≥ 20 is re-read as mass ≥ 0.95 (measured
  233–2790, unchanged);
- copy number (G5): unambiguous rounding ≈ Gaussian mass ≥ 0.95.

Bayes factor and log-likelihood ratio are reported as information, never as a
commit gate. This removes the "log-20 vs ratio-20" scale confusion and the
`K`-k-mer vs `K`-genome-count collision is left documented for a later cleanup.

## Validation

`check_wiki.py` 0 issues; root 251 / tests 492 all pass; `kmer_sphere_v23.py`
re-run under the mass-only commit still passes all G1–G7.
