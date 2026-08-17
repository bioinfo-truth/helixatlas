# V21f4r preregistration: fragment-aware frontier and artifact-aware presence

Issue: https://github.com/bioinfo-truth/helixatlas/issues/60

## Question and boundary

V21f4r asks whether the V21f4q failure can be repaired at the two layers actually
implicated by its attribution: path proposal and biological-presence evidence.
V21f4p class construction and its 0.05 likelihood-ratio set remain unchanged.

All V21f4q outcomes are revealed and are used only as development cases.  They
cannot be relabeled as validation.  New control instances use new cell identifiers
and seeds and are frozen before execution.  The six V21b reserved-heldout genomes
remain sealed; V21g and V22 remain blocked regardless of this mechanism result.

## Fixed mechanism

### Fragment-aware sphere proposal

The proposal search remains candidate-free and operates only on the observed
k-mer sphere.  Its bounded 512-state portfolio reserves paths under three views:

1. residual edge support;
2. adjacent-edge support carried by the same physical fragment;
3. diversity across the fragment signatures that drive residual routes.

The maximum retained path set is 256 and the major-path search remains frozen at
beam 128.  Fragment coherence can preserve a low-depth path for later testing but
does not itself authorize H1.

### Artifact-aware presence

V21f4o block likelihood is still computed, but a biological H1 now additionally
requires the same candidate-specific genome coordinate on independent
duplicate-collapsed fragments and at read cycles separated by at least five bases.
A multi-event path needs at least two such fragments; a one-event path needs three.
One fragment with many coherent changes becomes `molecule_or_cycle_ambiguous`, not
H1.  This explicitly separates path proposal from evidence of biological origin.

### Symmetric component set

The output reports the H0 path together with every member of the supported H1
evidence set.  It does not assume that the path found first is the major strain or
that the residual path is the minor strain.  Abundance labeling is deferred.

## Cases and experimental units

The mechanism pilot contains the six V21f4q cells attributed to frozen-beam
pruning and the one cell in which truth was selected as H0.  Retention uses the 36
complete-observable V21f4q cells whose truth was previously in the top set.
Summaries remain blocked by genome and locus; cells and seeds are nested technical
observations.

New controls are generated on all eight V21f4q loci with two fresh seeds per
sample type:

- 16 matched no-targets;
- 16 fixed-cycle systematic-error controls;
- 16 heterogeneous-chimera controls.

The control generator is unchanged except for the frozen fresh identifiers and
seeds, so the test is a new draw from the already specified artifact mechanisms,
not a newly tuned error model.

## Frozen endpoints and gates

All gates are conjunctive:

- truth enters the new frontier in at least five of six beam-pruned cases;
- truth remains in the new frontier for at least 34 of 36 retention cases;
- the H0-label-swap case retains truth in the reported component set;
- no single-fragment-only row is promoted to H1;
- at least half of the previously multi-fragment complete-positive H1 rows retain
  artifact-aware H1, while demotions are reported rather than hidden;
- zero new no-target, systematic-error, or heterogeneous-chimera H1 calls;
- zero false-unique control outputs;
- portfolio peak at most 512 states, zero reference candidates, deterministic
  output and peak RSS below 2 GiB.

A pass authorizes a separate fresh-control validation with new loci/seeds.  It
does not reopen V21f4q, authorize V21g, or establish production performance.  A
failure freezes the boundary and no gate or threshold may be repaired on the same
new controls.
