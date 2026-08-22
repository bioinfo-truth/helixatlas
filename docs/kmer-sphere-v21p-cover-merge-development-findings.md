# V21p cover-merge full development findings

Issue: [#116](https://github.com/bioinfo-truth/helixatlas/issues/116)

## Decision

V21p passed all 37 frozen gates. Observed path covers and neutral
multi-explanation opinions restore the complete V21j5 development behavior while
preserving the V21m/V21l isolated-error safety mechanism. This authorizes
designing a new genome-disjoint qualification; it is not itself qualification.

## Functional result

| Metric | V21j5 baseline | V21n complete-read merge | V21p cover merge |
|---|---:|---:|---:|
| recovered arms | 34 | 16 | 34 |
| lost baseline recovered arms | — | 18 | 0 |
| narrow correct recovery | 72.2% | 16.7% | 72.2% |
| narrow correct-minus-broken | +55.6 points | +11.1 points | +55.6 points |
| wide correct recovery | 66.7% | 38.9% | 66.7% |
| wide correct-minus-broken | +33.3 points | +11.1 points | +33.3 points |
| no-target H1 | 0 | 0 | 0 |
| chimera H1 | 0 | 0 | 0 |
| compatible-factor extraction abstentions | — | 30 | 0 |

The exact arm-level path decision digest remained
`5759ba20853f7fc506dca44640b10ddb9e01ac3ed1f0aa55ea880d78a382ca1e`.
There were no new recovered arms, wrong exact calls, source reuse, reference
candidates, rank pruning, or path creation.

## What the merge did

Thirty unique linear cover classes were observed across the development factors.
Seven nonlinear factor classes published neutral no-jurisdiction opinions. None
overlapped an extraction abstention. Neutral retained only factors already present
and compatible in E0; the merge audit recorded zero plugin-created presence.

Fifty-two baseline arms emitted H1 before denoise integration and 50 after it.
Six factor opinions were suppressed, affecting two baseline-H1 arms, but neither
was a truth-containing recovered arm. All 34 baseline recovered arms therefore
remained recovered.

Both V21m Q27 isolated-error controls remained unresolved, emitted no H1, and
did not abstain. Correct/broken pairing, input order, pair labels, and immutable
path-state checks all remained exact.

## Resource result

- maximum stored pathlets per extraction: 8 of 256;
- maximum events: 3 of 64;
- maximum relations: 2 of 128;
- maximum observation states: 39 of 512;
- maximum filter states: 50,986 of 200,000;
- maximum cell time: 3.56 seconds of 10;
- peak RSS: 0.481 GiB of 2.

The factor-cover representation therefore removed the functional abstention
without creating a storage or state-explosion problem.

## Interpretation and limitation

The V21n failure is resolved on development data. The correct abstraction is not
"one or two reads span a factor" but "the observed pathlets jointly cover the
factor at a consistent sphere resolution." A plugin without jurisdiction over a
nonlinear class should publish neutral, allowing the common merger to preserve
the input equivalence rather than interpreting neutrality as extraction failure.

The positive conclusion is narrower than a fully validated denoise caller. No
development factor received a V21l `biological_path` opinion. Most retained
factors were 54 compound passthrough instances, plus the seven nonlinear neutral
classes. Thus V21p proves non-destructive integration and error-control safety;
it does not yet show broad positive biological classification by the denoise
plugin.

The raw result field named `neutral_cover_status_counts` is a reporting-label
misnomer: it counts all deduplicated cover-class statuses (30 unique linear and
7 nonlinear), while the separate `neutral_multiexplanation_factor_count` is the
actual neutral count. No gate or decision depends on the mislabeled field.

## Next boundary

The next experiment requires a newly generated genome-disjoint panel outside all
historical ANI clusters. It should freeze the current code and test whether the
restored recovery, zero no-target/chimera H1, isolated-error suppression, neutral
semantics, and resource envelope generalize. The consumed V21k genomes must not
be reused as qualification evidence.
