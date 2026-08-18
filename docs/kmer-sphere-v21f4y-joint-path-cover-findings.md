# V21f4y findings: joint minimum sphere-path cover

## Decision

V21f4y passed every frozen development and fresh-confirmation gate.  Multiple
physical fragments can be combined into a finite minimum path-set problem on the
observed sphere, and this materially resolves exact identity in the fully
observable subset without introducing incorrect unique identities.  The result
is mechanism evidence, not production qualification: V21g and the reserved
heldout genomes remain sealed.

## What was implemented

The new solver separates four questions that were previously mixed together:

1. Which replicated non-major edge events exist?
2. Which events and corridor anchors are linked by the same physical fragment?
3. Which exact-length sphere walks satisfy each ordered fragment trace and, when
   informative, the paired-mate insert interval?
4. What is the smallest set of walks covering every structurally compatible
   event and linkage class, and is that optimal identity set unique?

All observed corridor walks are enumerated without score or rank pruning.
Explicit path/state bounds cause abstention.  Exact breadth-first set cover then
optimizes the number of added paths over the finite evidence universe.  Linkage
classes impossible under every fully enumerated walk are recorded as structural
artifacts.  A path set is not called unique when event groups lack physical
linkage, even if an algebraic cover happens to be unique.

The algorithm therefore scales with local sphere ambiguity and observed event
classes rather than with the number of theoretical reference strains.

## Revealed development

Development used 17 disclosed cells: the three V21f4w adaptive failures, eight
V21f4x loci under a 2.0x alternate/insert-220 condition, and six controls.

- Seven positives were jointly path- and presence-observable.
- Three of seven produced a unique path set; all three identities were correct.
- Five of seven had truth in an optimal witness path set.
- The three old adaptive failures remained safely multi-explanation.
- No control produced a unique path set.
- Maximum exact-enumeration frontier size was 1,428 states.
- Total runtime was 1.50 seconds.

An early linkage-only prototype produced a unique recombinant path because it
explained linked fragments while ignoring other replicated events.  Expanding
the set-cover universe to *all* replicated events exposed the correct rule: the
minimum hypothesis must explain all evidence, not only evidence already selected
by a candidate path.

## Prospective confirmation

Eight new loci were selected before read simulation: one predicted-high and one
companion locus in each of four genome blocks.  Every locus was at least 3 kb
from V21f4t, V21f4w, and V21f4x loci.  Four nested high-depth positive draws and
three controls per locus produced 56 cells.

| Frozen endpoint | Result | Gate | Decision |
|---|---:|---:|---|
| High-stratum identity-observable | 10 | at least 4 | pass |
| Companion identity-observable | 12 | at least 4 | pass |
| Correct unique identity | 15/22 = 0.682 | at least 0.40 | pass |
| Truth in an optimal witness | 19/22 = 0.864 | at least 0.70 | pass |
| Incorrect observable unique identity | 0 | 0 | pass |
| Control unique path set | 0/24 | 0 | pass |
| Enumeration/cover bound exceeded | 0 | 0 | pass |
| Reference candidates | 0 | 0 | pass |
| Deterministic replay | yes | yes | pass |

Peak RSS was 0.399 GiB.  Maximum exact-enumeration frontier size was 5,146,
well below the frozen 100,000-state bound.  Runtime was 5.98 seconds total with a
0.063-second median per cell.

## Geometry-stratified result

The companion stratum was nearly resolved: 11/12 observable cells had a unique
correct identity.  In the predicted-high repeat geometry, only 4/10 were unique
and correct; five remained minimum-path-set multi-explanations and one was
unlinked ambiguous.  Three high-pressure cells required a two-path minimum
explanation.

This is the clearest current localization of the remaining problem.  Joint
fragment cover largely resolves ordinary/companion repeat geometry, while the
highest reconvergence-pressure tandem repeats still preserve genuine path-order
equivalence.

## Insert-interval attribution

A post-confirmation diagnostic removed the insert cutoff by setting its allowed
z range effectively unbounded.  All 22 observable outcomes were unchanged:
15 unique correct, 19 containing truth, six multi-explanation, and one unlinked
ambiguous.  Therefore the gain on this panel came from ordered multi-fragment
path cover and mate anchor information, not from the numerical insert-length
cutoff.  Insert geometry is implemented and tested, but this experiment does not
show incremental benefit from the interval threshold itself.

## Main conclusion and next boundary

The user's central proposal is supported: multiple paired fragments can reduce a
large local sphere walk language to a small, sometimes unique, minimum path set.
This is substantially stronger than ranking candidates independently and avoids
assuming a predefined strain catalogue.

The remaining gap is concentrated in predicted-high tandem-repeat geometry.
The next mechanism should represent the 6/22 unresolved observable cells as
equivalence classes with explicit copy/order uncertainty, then ask whether depth
band consistency, longer fragments, or external references can split those
classes.  It should not force an arbitrary representative sequence.  Production
H1 emission also still requires integration with the existing artifact/presence
layer and an external heldout qualification.
