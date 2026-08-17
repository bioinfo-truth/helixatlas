# V21f4v preregistration: locally adaptive history and bounded stability

## Question and boundary

V21f4v asks whether a truth-blind, node-history escalation can recover paths lost
at sphere-node reconvergence while preventing a truncated hypothesis space from
emitting an unsupported unique H1 identity.  It does not change the V21f4u
path-observable or presence-observable estimands, artifact thresholds, likelihood
ratio, repeat denoising, or component construction.

The certificate is deliberately bounded.  It does not claim enumeration of every
possible genome sequence.  It certifies either (a) no frontier/path-output
truncation within the frozen structural constraints, or (b) identical caller
status and component sequence-hash set at the final two frozen search levels.

## Development data

Development may use only revealed data:

- the V21f4t proposal miss;
- the V21f4u fresh-seed proposal miss;
- all already revealed V21f4u confirmation cells as retention and artifact
  controls.

These observations can establish mechanism plausibility but cannot count toward
confirmation.  V21f4t and V21f4u remain frozen failures regardless of the result.

## Frozen caller mechanism

1. Start with a 512-state frontier and at most one saturated expansion to 768,
   reserving three histories per active sphere node.
2. If the final frontier is saturated and expanded states show more than one
   history at a reconverged node, rerun the same reads with six and then eight
   reserved histories per node.  Nodes with fewer observed histories receive no
   synthetic expansion.
3. If the initial result is neither beam-saturated nor path-output-truncated,
   label it `search_complete_within_bounds`.
4. Otherwise require the artifact-presence status and complete component hash set
   to be identical at history levels six and eight.  Label such output
   `search_stable_within_schedule`.
5. If the frozen schedule is not completed or the final two identities differ,
   report `search_incomplete_ambiguous`, emit no H1 component identity, and retain
   the stage candidates only as diagnostics.

The escalation trigger, stability test, and stopping level exclude truth,
sample/source label, reference candidates, fragment origins, and evaluation-only
observability labels.

## Fresh confirmation design

The independent unit is genome by locus.  Factor cells and the new technical seed
2026082301 are nested observations, not additional biological replicates.  The
panel retains the eight already selected genome/locus units and uses a fresh read
draw.  Each unit contributes:

- three two-strain cells: perfect 3-copy at 0.5x/220 bp/cycle quality,
  interrupted 3-copy at 2x/420 bp/constant quality, and interrupted 8-copy at
  0.5x/220 bp/constant quality;
- one no-target cell;
- one systematic-cycle-error cell;
- one heterogeneous-chimera cell.

This yields 24 positives and 24 controls.  V21g accessions remain sealed.

## Frozen gates

All gates are conjunctive:

- at least six path-observable and four presence-observable positives;
- path-observable proposal recall at least 0.90;
- zero loss of truth proposals found by the same-draw fixed-three stage;
- presence-observable H1 coverage at least 0.80;
- H1-conditional component truth at least 0.95;
- zero presence-unobservable H1 and at least four H1-bearing genome/locus units;
- zero uncertified reported H1;
- zero no-target, systematic-error, and chimera H1 and zero false unique control;
- no history level above eight;
- total expanded states at most 2.0 times the fixed-three first-stage work;
- deterministic result, zero reference candidates, peak RSS at most 2 GiB, and
  no reserved-heldout accessions opened.

## Stopping rule

Any failed gate freezes V21f4v without post-outcome threshold or schedule repair.
A pass authorizes only a separately preregistered fresh-locus validation.  It does
not directly authorize V21g and never reclassifies the previous frozen failures.
