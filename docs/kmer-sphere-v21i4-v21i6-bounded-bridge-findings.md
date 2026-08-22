# V21i4–V21i6 bounded sphere-bridge findings

## Decision

The bounded bridge mechanism is biologically and representationally positive,
but it is not ready to replace V21i3.  V21i4 and V21i5 both failed their frozen
full-development gates because the joint bridge/paired filter state exceeded the
resource and runtime envelopes.  V21i3 remains the current passing development
implementation.

This is a revealed development result.  The three bridge targets, the matched
artifact, and all V21i4/V21i5 outcomes were inspected during mechanism work; none
of these results is an independent confirmation or a held-out performance
estimate.  The source genome remains the independent unit.  Context, geometry,
sample type, and correct/broken arms remain nested technical observations.

## Mechanism

Reads still enter the system as ordered k-mer sphere walks without alignment.
Unique k-mers on the declared H0 scaffold anchor relative coordinates.  Ordered
read offsets vote on coordinates for non-H0 nodes, and at least 80% coordinate
agreement is required.

A bridge is licensed only when:

1. replicated non-major local evidence already defines a factor;
2. two observed endpoint k-mers have an inferred separation of 8–21 sphere
   edges;
3. the exact-length path space contains at most four explanations; and
4. a complete path uses at most one bridge.

For `k=20`, an 8-edge bridge is unique when the endpoint overlap is compatible.
A 21-edge bridge has one unconstrained middle base and therefore retains all
four theoretical paths.  The implementation stores each short bridge as a
macro transition: its internal nodes do not enter the persistent observed graph,
and complete locus paths are not materialized during inference.

The bridge is carrier completion, not evidence.  The post-V21i5 audit made this
boundary explicit: theoretical interior k-mers cannot satisfy local or paired
filters.  Only observed endpoints continue evidence matching; a bridge advances
paired distance by its hidden length.

## Targeted topology audit

Three previously unobservable positive cells each had one continuous missing
truth segment.  The matched artifact had a substantially longer segment.

| Cell | Context / geometry | Missing truth edges | Bounded truth recovered |
|---|---|---:|---:|
| GCF_019249765.2 | donor / wide | 21 | yes |
| GCF_032450655.1 | tandem repeat / narrow | 21 | yes |
| GCF_051861795.1 | substitution / wide | 8 | yes |
| GCF_949820605.1 | substitution / narrow artifact | 50 | no |

All three targets entered E0 and survived correct paired contraction.  The
50-edge artifact remained rejected.  Four matched no-target cells had no local
factor, so bridge discovery was not invoked and H1 remained zero.

This comparison also showed why raw shortest sphere distance is invalid: any
two 20-mers can be connected in at most 20 shifts.  The read-derived relative
coordinate supplies the required path length; without it, a 50-edge biological
gap could be incorrectly replaced by a short arbitrary connection.

## Frozen full-development replays

| Metric | V21i3 passing baseline | V21i4 global bridge | V21i5 factor-scoped bridge |
|---|---:|---:|---:|
| E0 truth-observable positive cells | 22 | 25 | 25 |
| Target bridge recovery | — | 3/3 | 3/3 |
| Artifact truth recovery | — | 0/1 | 0/1 |
| Narrow correct / broken | 66.7% / 11.1% | 72.2% / 16.7% | 72.2% / 16.7% |
| Wide correct / broken | 55.6% / 22.2% | 50.0% / 33.3% | 50.0% / 33.3% |
| No-target / chimera H1 | 0 / 0 | 0 / 0 | 0 / 0 |
| Resource-unresolved arms | 0 | 6 | 6 |
| Maximum visited filter states | 47,153 | 222,554 | 214,186 |
| Maximum cell time | 1.18 s | 52.78 s | 22.55 s |
| Maximum RSS | 0.400 GiB | 0.709 GiB | 0.763 GiB |
| Maximum persistent graph | 610 states / 621 edges | unchanged | unchanged |
| Full replay decision | pass | fail | fail |

V21i5 attached bridges only to a local-factor alternative when at least one
endpoint occurred in a read carrying that factor.  This reduced the largest
per-factor bridge set from 3,732 to 2,903 and more than halved worst runtime, but
did not eliminate the six unresolved paired arms.  The failure is therefore in
the joint temporary state representation, not persistent graph storage.

## Resource-envelope audit

The four V21i5 cells with a resource-unresolved arm were rerun with a 300,000
filter-state envelope and otherwise unchanged rules.  All four correct arms
resolved and retained truth.  Two broken arms still reached 300,001 states, and
two cells exceeded 10 seconds (10.623 and 10.800 seconds; the overall targeted
maximum was 13.577 seconds).  Increasing the state budget is rejected as the
next solution.

The durable audit is
`results/kmer_sphere_v21i6_bridge_resource_envelope.json`.

## Interpretation

The positive result is substantive: sparse reads plus sphere order and a bounded
single missing segment can recover real paths without strain candidates,
alignment, or guessing a single interior sequence.  It adds three observable
cells while preserving the targeted artifact and no-target boundary.

The failure is equally informative.  Thousands of bridge endpoint events are
currently crossed with multiple paired-pattern progress states in one generic
graph traversal.  Although persistent storage stays small, logically equivalent
histories are revisited.  Factor scoping reduces breadth but does not quotient
those histories strongly enough, especially in tandem repeats and wide inserts.

## Next implementation boundary

The next step should change representation, not thresholds:

1. decompose one-bridge inference into observed prefix, one bridge event, and
   observed suffix rather than mixing every macro edge into the general BFS;
2. quotient bridge variants by endpoint, exact length, factor provenance, and
   their effect on paired gap state;
3. index paired opinions against observed read segments so theoretical bridge
   interiors can never create evidence;
4. cache pair-independent E0 for the correct, broken-link, and read-order audits;
5. require zero unresolved arms, at most 10 seconds per cell, unchanged
   no-target/artifact safety, and non-regressed wide correct-minus-broken before
   another full replay.

Until those conditions are met, the bridge implementation is an experimental
mechanism on the draft V21i branch; V21i3 is the retained passing result.
