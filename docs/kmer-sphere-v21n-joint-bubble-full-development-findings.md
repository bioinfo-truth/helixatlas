# V21n joint-bubble full development replay findings

Issue: [#114](https://github.com/bioinfo-truth/helixatlas/issues/114)

## Decision

V21n failed 7 of 29 frozen gates and stops for algorithm discussion. No
threshold, fixture, extractor, or merge repair was made after the one-time
replay. This is an algorithm/integration failure, not an audit representation
defect.

## What remained correct

The underlying V21j5 path stack was exactly preserved. The arm-level path
decision digest remained
`5759ba20853f7fc506dca44640b10ddb9e01ac3ed1f0aa55ea880d78a382ca1e`.
All path-state immutability, subset, input-order, pair-label, correct/broken local
semantic, pair-independent proposal, no-target, chimera, reference, rank,
materialization, filter-state, runtime, RSS, and panel-sealing checks passed.

Maximum extraction state was small: 3 events, 2 relations, and 24 observation
states per arm. Maximum runtime was 3.00 seconds and RSS was 0.425 GiB. The
failure is not state explosion.

## Functional failure

| Metric | V21j5 baseline | V21n |
|---|---:|---:|
| recovered arms | 34 | 16 |
| narrow correct recovery | 72.2% | 16.7% |
| narrow correct-minus-broken | +55.6 points | +11.1 points |
| wide correct recovery | 66.7% | 38.9% |
| wide correct-minus-broken | +33.3 points | +11.1 points |
| no-target H1 | 0 | 0 |
| chimera H1 | 0 | 0 |

Thirty compatible-factor arms became extraction abstentions, representing 15
positive cells identically under correct and broken pairing. Those abstentions
caused most of the 18 lost baseline recovered arms. Only six factors were
actively suppressed by single-base opinions; 38 compound factors passed through.
No development factor received a V21l biological-path opinion.

The abstentions span every biological context and concentrate in sparse narrow
geometry: 10 donor, 8 substitution, and 12 tandem-repeat arms; 20 narrow and 10
wide arms. Their exact correct/broken symmetry confirms that the failure occurs
in the pair-independent extraction layer rather than paired-link inference.

## Root cause

V21m extraction required at least two individual reads to contain the complete
directed factor walk. That worked on the three targeted components, but it is
not a valid general requirement for E0. A real sphere factor is commonly
supported by a cover of partially overlapping reads: no single read needs to
span the whole bubble. Requiring complete-read support converts valid collective
path evidence into `insufficient_complete_anchored_reads`, and the conservative
merge then abstains on the entire compatible factor.

This directly validates the earlier conceptual warning: sparse reads should be
combined through their ordered sphere overlap, rather than judged as standalone
complete paths.

## Algorithm choices requiring discussion

A remediation should not merely change abstention to pass-through. It should
replace complete-read support with an auditable ordered factor-cover object:

1. project each read's supported factor interval and quality onto sphere-relative
   coordinates;
2. compute all minimal source-independent interval covers of the factor without
   materializing complete sequence paths;
3. split disconnected or conflict-bearing portions into explicit subevents;
4. let local overlaps contribute cover continuity and introduce paired links only
   after the local cover is fixed;
5. evaluate error versus biological explanations over the cover, preserving
   multi-explanation classes when coverage cannot resolve the event;
6. make a neutral denoise opinion distinct from resource abstention, so lack of
   model jurisdiction does not veto an otherwise supported compound factor.

The failed V21n artifact remains the development baseline for this integration
question. No new qualification issue is authorized.
