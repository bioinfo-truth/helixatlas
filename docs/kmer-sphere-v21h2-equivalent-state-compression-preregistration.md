# V21h2 exact equivalent-state compression preregistration

Issue: [#106](https://github.com/bioinfo-truth/helixatlas/issues/106)

V21h1 passed every plugin/merge semantic invariant and both paired-effect
gates, but explicitly abstained in 10 of 144 arms. V21h2 is a paired replay on
the same development cells; it changes only representation of states that are
provably equivalent before a configured resource bound is applied.

Raw seed offsets are converted to quality-aware pathlet potentials first.
Offsets producing identical positioned potentials are one state; rejected
offsets are not materialized. For two interacting factors, retained Cartesian
placements are stored as an exact run-length encoded relation between their
start ranges. No offset is selected by rank and no compatible relation is
discarded. The existing 12-offset, 20,000-retained-state, 100,000-placement,
10-second, and 2-GiB limits remain unchanged.

The V21h1 result is immutable and serves as the paired pre-change control.
V21h2 must preserve its architecture, wide/narrow effect, context, and safety
gates while reducing resource abstentions to zero. Failure is published
without further repair in this iteration. The consumed V21g panel remains
sealed.
