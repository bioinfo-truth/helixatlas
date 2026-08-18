# V21f5 integrated-caller preregistration

Issue: https://github.com/bioinfo-truth/helixatlas/issues/78

## Question and caller boundary

Can the existing short paired-read evidence be exposed as one conservative caller
without confusing structural path uniqueness with biological alternate presence?
V21f5 changes no read length, abundance, insert threshold, depth-band threshold,
or reference panel.  It composes the frozen V21f4s artifact-aware presence rule
with V21f4y exact joint path cover and V21f4z equivalence reporting.

The caller state machine emits `h1_unique_path`, `h1_repeat_equivalence`,
`h1_path_set_equivalence`, or `h1_identity_ambiguous` only after artifact-aware
presence is `h1_added`.  Otherwise it emits H0, presence ambiguity, or insufficient
evidence and suppresses every structural identity hash.  Truth and observability
labels are used only after calling for evaluation.

## Development integration audit

Re-run the revealed V21f4z panel from the same materialized pair multisets.  This
stage may test interfaces and reporting, but may not tune the presence rule,
depth band, joint-cover bounds, or identity thresholds.  It must produce no
control H1, no incorrect unique call in the identity-observable stratum, no
identity leak when presence fails, deterministic output, and zero reference
candidates before fresh confirmation is frozen.

## Fresh genome-blocked confirmation

Use four local assemblies absent from every V21 development and reserved-heldout
panel: `GCF_026015285.1`, `GCF_026015295.1`, `GCF_026015325.1`, and
`GCF_026015345.1`.  In each genome choose one predicted-high 6-base-repeat locus
and one companion 10-base-repeat locus using only pre-read sphere geometry.

At each of eight genome-loci draw two nested technical seeds for each of two
fixed short-read conditions:

- 8-copy interrupted repeat, alternate depth 2.0x, insert mean 220, constant quality;
- 5-copy interrupted repeat, alternate depth 0.5x, insert mean 420, cycle quality.

Add one concurrent no-target, systematic cycle-error, and chimera control per
locus.  Genome by locus is the independent unit; conditions and technical seeds
are nested observations.  Cell execution order is a seeded opaque shuffle.

## Frozen estimands and gates

Report path observability, presence observability, presence H1 coverage,
combined truth-in-reported-identity recovery, identity accuracy conditional on
H1, correct unique recovery, equivalence width, ambiguity, and every false H1
or false unique separately.  Unit-macro rates average genome-locus rates rather
than treating technical seeds as independent.

Before read outcomes, require:

- at least four identity-observable cells in each geometry stratum and at least
  four evaluable genome-locus units;
- unit-macro presence-observable H1 coverage at least 0.70;
- unit-macro combined truth-reported recovery at least 0.70;
- truth represented in at least 0.80 of identity-observable H1 calls;
- unit-macro correct unique recovery at least 0.25;
- zero incorrect observable unique calls, zero presence-unobservable H1 calls,
  zero control H1/unique calls, and zero structural-identity leaks across a
  failed presence gate;
- no search bound exceeded, deterministic replay, peak RSS at most 2 GiB, and
  zero reference candidates.

Any failed conjunctive gate freezes the result without seed, locus, condition,
threshold, or bound repair.  Passing authorizes a V21g design review but does not
open reserved V21b heldout outcomes or claim production qualification.
