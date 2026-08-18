# V21f5 findings: integrated presence and identity caller

## Decision

V21f5 fails one frozen conjunctive gate and therefore does not authorize V21g.
The biological and safety endpoints all pass. The sole failure is the exact
joint-cover capacity envelope: one identity-observable positive contains 13
fragment-linkage classes against a frozen maximum of 12. The caller abstains
safely rather than forcing a path. Reserved V21b heldout genomes remain sealed.

## What was integrated

The new caller-facing state machine separates two questions:

1. Does cross-fragment, read-cycle-diverse evidence support a non-major path?
2. Conditional on that H1 presence decision, what exact path information does
   the rank-free joint sphere cover support?

Structural identity hashes are suppressed unless question 1 passes. An H1 can
then report a unique path, a repeat-equivalence class, a multi-path-set
equivalence, or identity ambiguity. No truth, source label, reference strain
candidate, or permutation null enters the call.

## Revealed integration audit

On the 40 revealed V21f4z cells, all interface and safety gates passed. Ten
positives were jointly path- and presence-observable; nine emitted H1, eight
reported a set containing truth, and six were correct unique paths. There were
zero incorrect unique calls and zero H1/unique calls among 24 controls.

## Fresh genome-blocked confirmation

Four assemblies absent from all previous V21 panels supplied one predicted-high
and one companion locus each. Two positive conditions and two nested technical
seeds per locus yielded 32 positives; one no-target, systematic-error, and
chimera per locus yielded 24 concurrent controls. Genome by locus, not seed,
was the independent unit.

| Endpoint | Result | Gate | Decision |
|---|---:|---:|---|
| High identity-observable cells | 4 | at least 4 | pass |
| Companion identity-observable cells | 5 | at least 4 | pass |
| Evaluable genome-locus units | 7 | at least 4 | pass |
| Unit-macro presence H1 coverage | 0.750 | at least 0.70 | pass |
| Unit-macro truth-reported recovery | 0.786 | at least 0.70 | pass |
| H1-conditional truth represented | 7/8 = 0.875 | at least 0.80 | pass |
| Unit-macro correct unique recovery | 0.643 | at least 0.25 | pass |
| Incorrect observable unique | 0 | 0 | pass |
| Presence-unobservable H1 | 0 | 0 | pass |
| Control H1 / unique | 0/24 / 0/24 | 0 / 0 | pass |
| Identity leak through failed presence | 0 | 0 | pass |
| Search capacity stops | 1 true bound | 0 | **fail** |
| Reference candidates | 0 | 0 | pass |

Output was deterministic and peak RSS remained below 2 GiB.

## Geometry and information boundary

All five identity-observable companion cells emitted correct unique paths. In
the predicted-high repeat stratum, four cells were observable: one correct
unique, one truth-containing repeat class, one presence-gated H0, and one safe
capacity abstention. This preserves the V21f4y/z conclusion that remaining
ambiguity is concentrated in high-pressure tandem-repeat geometry.

The low-abundance/wide-insert condition produced zero path-and-presence-observable
cells across 16 draws. It therefore supplies no identity accuracy estimate.
Its zero H1 results are safe but do not demonstrate low-abundance sensitivity.
More insert span cannot compensate when the alternate event itself is not
observed and replicated.

## Bound attribution

The frozen summary conservatively marked two `search_incomplete_ambiguous` rows.
Read-only attribution separates them:

- one unobservable 0.5x cell had `no_complete_major_path`; this is an appropriate
  abstention, not a capacity overflow;
- one observable high-pressure cell had 13 linkage classes, one above the frozen
  limit of 12.

A diagnostic-only run with a limit of 16 completed with only four exact paths,
497 peak states, and 102 evidence classes. It returned a two-path equivalence
containing truth—not a forced unique call. This does not change the frozen
failure, but it shows that the missing report is an artificial class-count
ceiling rather than biological non-identifiability or state explosion.

## Next boundary

The next optimization should remain within the same short reads: replace the
fixed raw linkage-class ceiling with a preregistered resource-aware envelope or
an exact equivalence quotient over linkage classes that impose the same path
language. It must preserve all evidence obligations, explicit state/RSS bounds,
zero control H1, and equivalence reporting. A separately frozen replay plus new
geometry-blocked confirmation is required before V21g readiness can be claimed.
