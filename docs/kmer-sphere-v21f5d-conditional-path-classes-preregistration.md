# V21f5d paired-fragment conditional path classes

Issue: https://github.com/bioinfo-truth/helixatlas/issues/86

## Frozen question

After artifact-aware presence has passed H1, can paired reads be represented as
ordered sphere pathlets plus fragment interval constraints so that identity is
first reported as an equivalence class and only collapsed when the observations
actually determine one sequence?

The frontier string is used only as a coordinate scaffold. Its unobserved bases
are not accepted as identity evidence.

## Revealed-label development set

- Wide insert: `GCF_026015545.1_v21f5b_1`, technical seed `2026090101`,
  insert mean 420 bp. Existing result: presence H1, path unobservable.
- Overlap insert: `GCF_026015515.1_v21f5b_1`, technical seed `2026090202`,
  insert mean 220 bp. Existing result: presence H1, path unobservable.
- Matched no-target, systematic-error, and chimera cells at the same loci.

This is explicitly a small, revealed-label mechanism test. It is not a fresh
generalization estimate.

## Fixed method

1. Require an artifact-eligible H1 row; presence H0 cannot emit an identity.
2. Collapse exact duplicate read-pair families.
3. Infer up to 220 bp of each common flank from observed read k-mers.
4. Retain only supporting molecules with compatible paired-fragment geometry.
5. Project each mate as an ordered pathlet and retain the pair insert constraint.
6. Fix entrance and exit anchors. Elsewhere, require at least two independent
   molecules and combine Phred likelihoods; retain every base within log(100)
   of the best base.
7. Report an exact sequence only if all positions are singleton constraints.
   Otherwise report fixed segments and unresolved or ambiguous intervals.

## Frozen gates

- Wide-insert truth belongs to at least one conditional class and at least 40
  non-anchor positions are fixed.
- Overlap-insert class converges to the exact truth sequence.
- All matched controls emit zero conditional H1 classes.
- Output is deterministic, duplicate collapse remains active, reference
  candidate count is zero, and the full unit suite passes.

## Exclusions

Truth sequence, source label, sample type, reference candidate sequence,
fragment start, realized insert, observability label, and permutation null are
excluded from caller input. Equal-length local paths only are in scope. A
wildcard interval is not an inferred sequence and arbitrary indels or the
sealed V21g heldout panel are not evaluated.
