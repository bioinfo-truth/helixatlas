# V21f4v findings: locally adaptive history and bounded stability

## Decision

V21f4v passed every frozen confirmation gate and authorizes a separately
preregistered fresh-locus validation.  It does not reclassify the V21f4t or
V21f4u failures and does not authorize V21g.

The result has a strict interpretation.  The new technical draw confirmed that
the certificate wrapper is non-regressive, deterministic, reference-free, and
artifact-safe, but none of its 48 cells activated the history escalation branch.
Independent confirmation of `3 -> 6 -> 8` adaptation therefore remains a design
coverage gap.  The branch itself has positive evidence only on the two revealed
proposal misses used for mechanism development.

## Mechanism

The caller begins at three histories per active sphere node.  It escalates to six
and eight only when the final 768-state frontier is saturated and multiple
histories reconverge on at least one node.  The trigger never sees truth,
observability labels, sample type, or reference candidates.

An untruncated first stage receives `search_complete_within_bounds`.  A saturated
search can emit H1 only if the complete caller identity -- artifact-presence state
plus unordered component sequence-hash set -- is identical at history levels six
and eight.  Otherwise the result becomes `search_incomplete_ambiguous` and no H1
component identity is reported.  This is a bounded stability certificate, not a
claim that all possible genome paths were enumerated.

## Revealed development result

| Cell | History 3 | History 6 | History 8 | Certified result |
|---|---|---|---|---|
| V21f4t miss | H1, 4 components | H1, 7 components | H1, same 7 components | stable H1 with truth |
| V21f4u miss | H0, 1 component | H1, 7 components | H1, same 7 components | stable H1 with truth |

Both known misses were recovered, both terminal component sets were exactly
stable, and neither result required a reference catalogue.  On all 48 revealed
V21f4u cells, path-observable proposal recall increased from fixed-three 8/9 to
9/9.  Only the known fresh miss escalated, no fixed-three truth hit was lost, all
presence-observable cells emitted a truth-containing H1 component, and all three
control classes retained zero H1.  Total expanded-state work was 1.680 times the
fixed-three first-stage work.

These are development observations and cannot promote the caller by themselves.
An initially accidental replay with the V21f4v materializer was discarded before
contract generation; the archived development artifact strictly replays the
original V21f4u reads with the V21f4u materializer.  Confirmation uses distinct
V21f4v cell identifiers and a separately frozen read draw.

## Frozen fresh-seed confirmation

| Endpoint | Result | Gate | Decision |
|---|---:|---:|---|
| Path-observable positives | 10 | at least 6 | pass |
| Presence-observable positives | 6 | at least 4 | pass |
| Path-observable proposal recall | 10/10 = 1.00 | at least 0.90 | pass |
| Lost fixed-three truth proposals | 0 | 0 | pass |
| Presence-observable H1 coverage | 6/6 = 1.00 | at least 0.80 | pass |
| H1-conditional component truth | 6/6 = 1.00 | at least 0.95 | pass |
| Presence-unobservable H1 | 0 | 0 | pass |
| H1-bearing genome/locus units | 4 | at least 4 | pass |
| Uncertified reported H1 | 0 | 0 | pass |
| No-target / systematic / chimera H1 | 0 / 0 / 0 | 0 each | pass |
| False unique control | 0 | 0 | pass |
| Expanded-state ratio | 1.000 | at most 2.0 | pass |

The 24 controls resolved as follows: all eight no-target cells were H0-sufficient;
all eight systematic-error cells were molecule/cycle ambiguous; six chimeras were
H0-sufficient and two non-identifiable.  No control became H1.

All 48 cells were untruncated at history level three, so all received
`search_complete_within_bounds`; zero cells were terminally stable through an
actual escalation, and zero were `search_incomplete_ambiguous`.  Peak RSS was
0.328 GiB.  Runtime totaled 6.28 seconds with a 0.075-second median per cell.
Output was deterministic and reference-candidate count remained zero.

## Interpretation

The important algorithmic advance is not the number eight.  The caller now has a
truth-blind mechanism for distinguishing a stable biological identity from an H1
that appears only because a bounded search discarded competing histories.  The
work still depends on observed reconvergence pressure, not on the number of
catalogued strains.

The formal pass is evidence for safety and non-regression, not yet an independent
replication of adaptive recovery.  A fresh-locus experiment should therefore be
blocked on locus geometry that predicts reconvergence pressure before reads are
simulated, while preserving genome/locus as the independent unit.  Its co-primary
endpoints should be:

1. recovery and terminal stability among predeclared saturated-reconvergence
   cells;
2. zero H1 emission when the final two component identities disagree;
3. unchanged complete-/presence-observable recall and artifact specificity on an
   unselected companion stratum.

Only that experiment can decide whether the adaptive branch generalizes.  V21g
remains sealed until the remediation route, including this structural-coverage
gap, has a separately frozen fresh-locus result.
