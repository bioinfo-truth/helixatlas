# V21w phase-observable short-read challenge findings

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/123>

## Decision

V21w passed all frozen development and safety checks. The V21u persistent
fragment scaffold plus V21v molecule-normalized phase merger is retained. This
is a controlled mechanism validation, not a production-caller qualification.

## Main result

The complete randomized replay contained 96 matched factorial blocks and 288
arms. In every block, phased and unlinked arms had the exact same multiset of
oriented read sequences and qualities. The only deliberate difference was
whether the two event-covering ends retained a shared physical-molecule
identity.

All 96 phased arms improved the exact two-event truth-combination competitor
margin. The gain was exactly +1.0 for one phase-informative molecule in all 48
matched rows and exactly +4.0 for four molecules in all 48 rows. Consequently,
all 48 nested 1-to-4 molecule comparisons were monotonic. Event separation
(140/200 bp), marginal alternate depth (5/9 reads per event), and insert SD
(5/25 bp) did not alter the incremental phase contribution.

The truth combination was already rank 1 in all 192 positive arms before phase
was considered, so no rank improvement was possible. This ceiling effect is
why the prespecified competitor margin, rather than rank alone, is the useful
primary response here. V21w demonstrates calibrated incremental support; it
does not yet show rescue of a misranked true combination.

## Safety and representation findings

- Both requested substitutions were extracted in every positive arm; all exact
  truth combinations remained in local Top-K.
- Unlinked arms published zero informative phase molecules. Phased arms
  published exactly the requested one or four.
- One physical molecule contributed at most one total phase log-weight unit;
  no read sequence, quality, cover-growth, or insert evidence was rescored.
- All 96 matched-major-only arms created zero alternate path events.
- Candidate carriers were unchanged and every paired event relation was
  evaluated exactly once.
- Three independent equal-conflict source contexts each retained exactly two
  tied best phased explanations. The merger did not collapse genuine
  multi-interpretation evidence into a false unique call.
- The joint state stayed local: four complete combinations, maximum priority
  queue size three, maximum arm runtime 0.0043 seconds, and peak RSS 0.282 GiB.

An explicit zero-weight relation was used only to expose the two independent
event blocks as one post-hoc combination in the unlinked comparison. It carried
no evidence atom, changed no score, and was applied identically as an evaluation
device rather than a biological plugin.

## Interpretation and next boundary

This result supplies the missing positive control for V21v: when a fragment
really observes two distinct local path events, the sphere-based endpoint lifts
recover that long-range phase and the merger adds one bounded vote per molecule.
The exact linear 1/4 response also confirms there is no hidden per-placement or
per-coordinate double counting in these aperiodic contexts.

The next useful challenge should move beyond a rank-1 ceiling. Freeze a matched
decoy design in which equal or slightly stronger marginal single-event evidence
favors the wrong cross-event combination, while a small number of genuine
paired fragments supports the true combination. The primary question becomes
whether phase rescues truth rank without harming major-only or equal-conflict
multi-explanation safety. Repetitive/multi-coordinate contexts should remain a
separate later axis so that mechanism rescue and repeat quotienting are not
confounded.
