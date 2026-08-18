# V21f6b prospective residual-pathlet confirmation

Issue: [#94](https://github.com/bioinfo-truth/helixatlas/issues/94)

## Question

Does the frozen V21f6a candidate-free discovery rule recover
truth-compatible local path languages on newly selected genomes, loci, and read
seeds while emitting no pathlet plugins in matched no-target,
systematic-cycle-error, or chimera controls?

The implementation and thresholds are held fixed. V21f6b is a prospective
confirmation, not another threshold-development pass. Any failed gate will be
reported without post-outcome repair.

## Units and blocking

The independent unit is a genome by locus. Four accessions are selected by a
seeded hash from locally available genomes absent from every earlier contract:

- `GCF_025151535.1`
- `GCF_009494875.1`
- `GCF_024330845.1`
- `GCF_024330705.1`

Sequence-only eligibility rules choose one predicted-high and one companion
geometry locus per genome, producing eight units. Two technical read seeds are
nested within each unit and are not treated as independent biological
replicates. Primary recovery is averaged first within genome-locus units, then
across units. Geometry-stratum summaries are secondary blocked analyses.

## Factor cells

Every locus and technical seed receives four cells with insert mean 420 bp and
the same cycle-dependent quality profile:

1. `two_strain`: 10× major plus 2× alternate; the alternate contains an
   interrupted eight-copy tandem-repeat branch.
2. `no_target`: 10× major only.
3. `systematic_error`: 10× major with unchanged quality values and a three-base
   correlated error window in 25% of fragments.
4. `chimera`: 10× major with heterogeneous breakpoints and rotated mate donors
   in 25% of fragments.

Systematic-error starts are deterministically blocked across cycles 25, 65, and
105. The two new technical seeds are `2026090501` and `2026090502`. All pairs are
opaque shuffled before caller input.

This is a 4 genomes × 2 loci × 2 seeds × 4 cell types = 64-cell design: 16
positives and 48 controls.

## Frozen caller

V21f6a remains unchanged:

- k = 21;
- exact duplicate paired observations count as one molecule;
- at least two independent molecules must reproduce a coordinate-consistent
  non-major chain;
- the merged chain must contain at least three base events relative to major;
- less than half of event support may fit one raw three-cycle window;
- each incompatible chain becomes a separate `PairedPathletConstraintPlugin`;
- incomplete chains remain conditional `PathLanguage` objects;
- zero strain candidate sequences and no permutation null.

The old complete-path presence stage is replayed only as a comparator. It does
not filter V21f6b discovery.

## Endpoints and gates

Primary endpoints are evaluated in the truth-defined presence-observable subset
and aggregated at the genome-locus level.

- At least four genome-locus units contain one or more presence-observable
  positive technical cells.
- Unit-macro conditional-H1 recovery is at least 0.50.
- Every emitted positive language accepts truth and no partial pathlet emits a
  unique identity.
- At least one presence-observable `h0_sufficient` miss from the old complete
  path stage is rescued as a conditional path, exercising the target mechanism.
- No presence-unobservable positive emits H1.
- All 48 controls emit zero plugins, H1 calls, and unique identities.
- Input-order reversal is deterministic and plugin replay is idempotent.
- No resource bound is reached; peak RSS is below 2 GiB.
- Reference candidate count is zero.

Truth is used only after calls are frozen to score observability and containment.
Caller input excludes truth sequence, source label, sample type, fragment start,
realized insert, observability, reference candidates, and permutation null.

## Stopping rule

The machine-readable contract and the hash of
`helixatlas_path/residual_pathlets.py` are committed before materialization.
Failure freezes V21f6b and triggers attribution under the same outputs; it does
not authorize tuning. V21g reserved heldout accessions remain sealed.

