# V21f5a findings: state-bounded exact cover

## Decision

V21f5a fails two frozen gates and does not authorize V21g.  The development
replay confirms that removing the raw 12-linkage ceiling repairs the known
V21f5 capacity stop without changing any of 54 previously completed calls.
However, the fresh panel did not independently exercise that mechanism and
revealed one incorrect unique identity.  Reserved V21b heldout remains sealed.

## Mechanism implemented

The raw linkage-class precheck can now be disabled while retaining the limits
that directly measure exact-search work: 128 total evidence classes, 100,000
partial states, 4,096 complete paths, 100,000 cover states, two retained optimal
identity sets, 256 repeat-equivalence members, and 2 GiB RSS.  No observed event
or fragment linkage is merged or discarded to fit a budget.

## Revealed V21f5 replay

All replay gates passed:

- the 13-versus-12 cell completed at 497 peak states and became a
  truth-containing two-path-set equivalence;
- the `no_complete_major_path` cell remained a non-H1 abstention;
- all 54 V21f5 cells that had previously completed retained identical call
  states and reported member hashes;
- old controls remained 0 H1/unique, with zero incorrect unique or resource
  overflow.

This validates the code change on the known defect, but it is revealed evidence.

## Fresh genome-blocked confirmation

Four new V21-disjoint genomes contributed one predicted-high and one companion
locus each.  Four nested technical seeds at the fixed short-read stress condition
produced 32 positives; 24 concurrent no-target, systematic-error, and chimera
controls were added.  Genome by locus was the independent unit.

| Endpoint | Result | Gate | Decision |
|---|---:|---:|---|
| High identity-observable | 13 | at least 4 | pass |
| Companion identity-observable | 10 | at least 4 | pass |
| Evaluable genome-locus units | 7 | at least 4 | pass |
| Unit-macro presence H1 coverage | 0.952 | at least 0.70 | pass |
| Unit-macro truth-reported recovery | 0.917 | at least 0.70 | pass |
| H1-conditional truth represented | 21/22 = 0.955 | at least 0.80 | pass |
| Unit-macro correct unique recovery | 0.512 | at least 0.25 | pass |
| Incorrect observable unique | 1 | 0 | **fail** |
| Fresh completed cells above 12 linkage classes | 0 | at least 1 | **fail** |
| Control H1 / unique | 0/24 / 0/24 | 0 / 0 | pass |
| Presence-unobservable H1 | 0 | 0 | pass |
| Retained resource overflow | 0 | 0 | pass |
| Reference candidates | 0 | 0 | pass |

Fresh maximums were six linkage classes, 76 total evidence classes, 36 completed
paths, 3,387 peak states, and 0.384 GiB RSS.  Execution was deterministic.

## Why the incorrect unique occurred

The wrong path was only one base from truth.  Truth was present among the 28
fully enumerated paths and explained 67 of 68 compatible evidence classes.  The
reported path explained all 68.  The deciding class was one two-mate linkage
trace contributed by a single physical fragment (`fragment:0020`); truth had no
exact placement for that error-bearing fragment, while the wrong path had insert
z = 0.4.

The edge support makes the attribution decisive:

- 17 of the truth path's 21 exclusive edges were supported by 14--15 fragments;
- every one of the wrong path's 21 exclusive edges was observed in only one
  fragment;
- removing only the deciding singleton linkage obligation changed the exact
  answer from wrong unique to a two-member equivalence containing both truth and
  the one-base alternative.

Thus the error is not caused by the removed class ceiling or state expansion.
It exposes a deeper rule mismatch: the solver requires every singleton fragment
phase to be explained exactly, even though sequencing errors are expected.  The
artifact-aware presence gate proves that an alternate path exists, but it cannot
make a singleton phase observation reliable enough to select one exact identity.

## Next boundary

The next short-read-only remediation should add a **fragment-jackknife uniqueness
certificate** or an explicit fragment error/background component.  A unique path
must remain unique when any one singleton linkage class is treated as an error
explanation; otherwise the caller reports an equivalence class.  This preserves
all evidence for presence and scoring while preventing one physical fragment
from vetoing a highly replicated path.  Development should first replay the one
false unique, then a separately frozen fresh confirmation must cover both
singleton-sensitive and high-linkage geometries before V21g.
