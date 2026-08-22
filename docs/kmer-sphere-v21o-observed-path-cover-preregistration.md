# V21o observed path-cover mechanism preregistration

Issue: [#115](https://github.com/bioinfo-truth/helixatlas/issues/115)

## Question and boundary

Can several pair-independent, partially overlapping read pathlets jointly certify
a replicated local factor when no read contains the complete factor walk?

V21o is a targeted mechanism study, not a caller qualification. The experimental
unit is a frozen local E0 factor/component. Reads and factor edges are nested
observations and are not counted as independent experimental replicates. Cases are
blocked by biological context and fragment geometry.

## Frozen positive cases

Four revealed V21n positive components are selected before V21o outcomes:

- narrow donor segment, GCF_009493705.1;
- narrow donor segment, GCF_051861795.1;
- narrow substitution, GCF_009493705.1;
- wide substitution, GCF_949820605.1.

Their frozen input audit shows a linear replicated factor, at least two distinct
read sources per factor edge, one coordinate explanation, and no complete spanning
read. A nonlinear narrow tandem-repeat component from GCF_026015265.1 is retained
as a boundary control: it must remain an explicit multi-explanation class rather
than being linearized or ranked.

## Mechanism

Each exact unique oriented read contributes maximal sphere-edge runs projected to
the existing resolution coordinate carrier. Pathlets are quotiented by factor
origin. A cover is complete only when every factor edge has the configured number
of distinct read sources. Multiple complete origins remain multiple explanations;
no winner is selected.

The extractor may create a local event only from one complete cover. Single-base
quality is read at the divergent coordinate; compound factors preserve all local
support but remain outside the single-base denoise likelihood. Paired links are
constructed only after local extraction.

No entrance-to-exit path is materialized. There is no candidate rank, reference
strain candidate, or read-subset enumeration.

## Matched controls

- Delete every pair observing one frozen midpoint factor edge while keeping the
  original E0 factor fixed; this must produce an incomplete-cover abstention.
- Give two disjoint source pairs complete pathlets at two origins; both cover
  explanations must be preserved.
- Duplicate one exact read; local cover and extraction semantics must not change.
- Reverse pair input order and rename pair labels; semantics must not change.
- Correct and broken pairing must have identical local cover/extraction semantics.
- Replay the two V21m isolated-error controls; both must remain unresolved without
  presence support.

## Gates and stopping rule

- all four positive factors have one complete cover and zero complete spanning
  reads;
- all four extract without the former complete-read abstention;
- all four covers have at least two distinct read sources on every edge;
- the deleted-midpoint control is incomplete and does not create an event;
- the coordinate-conflict control retains two complete explanations;
- the nonlinear tandem-repeat boundary remains explicit and unmaterialized;
- exact-duplicate, input-order, pair-label, and correct/broken local invariance;
- V21m error controls remain unresolved without H1;
- pair identity is absent from local cover construction;
- zero full-path materialization, rank pruning, or reference candidates;
- maximum 256 stored pathlet states, 10 seconds per case, and 2 GiB RSS.

Run the frozen targeted study once and publish every gate. Any algorithm,
resource, or scientific anomaly stops for discussion. A clean pass authorizes a
separate full-development integration replay; it does not qualify the caller.
