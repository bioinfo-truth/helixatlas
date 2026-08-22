# V21s local equivalence merger oracle preregistration

Issue: [#119](https://github.com/bioinfo-truth/helixatlas/issues/119)

## Purpose

V21s tests an architecture contract, not biological qualification.  It builds
an exact local oracle in which biological evidence changes relative weights or
refines a local path class but never deletes an explanation for failing a read,
pair, coordinate-vote, or denoise threshold.

The synthetic fixtures are deterministic software checks developed with the
implementation.  Before inspecting the V21q/V21r shadow projection, this
document freezes the artifact-level semantics audit and its interpretation.

## Frozen inference contract

- calculation is confined to evidence-connected local factor components;
- disconnected components are retained separately, never multiplied into a
  global path set;
- path alternatives, inconsistency causes and paired compatibility are local
  variables in the same exact factor graph;
- neutral and unresolved plugin opinions preserve their input alternatives;
- only an explicit logical conflict may eliminate an alternative;
- the same physical observation channel cannot be reused by two opinions;
- evidence opinions are canonicalized, so plugin order cannot change results;
- unexplained residuals may propose a new local alternative;
- no biological hard threshold, rank pruning or state cap is present in the
  reference oracle.

## Deterministic software fixtures

Eight checks cover singleton alternate evidence, overlapping local reads,
repeat multi-coordinate ambiguity, sparse paired relations, continuous
error-to-minor-strain state movement, residual-driven path refinement, opinion
order invariance and physical-observation de-duplication.

These fixtures establish interface semantics only.  They do not estimate
sensitivity, specificity or strain-call calibration.

## Revealed-artifact shadow audit

The shadow audit reads the already-revealed V21q and V21r result artifacts.  It
has two distinct roles:

1. count hypotheses that were deleted upstream by V21r admission or boundary
   rules; these cannot be reconstructed from a derived result table and will
   be reported as upstream information loss, never claimed recovered;
2. replay downstream V21q `paired`, `extraction`, and `compound` noninformative
   states through opaque local alternatives to verify the new merger semantics.

The opaque shadow alternatives test preservation only.  They do not use a
truth sequence, reconstruct a path, or establish that the retained alternative
is biologically correct.

## Required checks

1. source artifacts remain byte-identical;
2. the oracle reports no biological hard threshold;
3. no global Cartesian product is materialized;
4. insufficient paired information is neutral and preserves a local factor;
5. extraction-unresolved preserves the local factor rather than vetoing H1;
6. compound-unresolved preserves all latent causes without automatically
   assigning a biological label;
7. upstream deleted hypotheses are explicitly reported and not reinterpreted
   as recovered.

Failure of any check stops plugin integration.  Passing retains the oracle and
authorizes a separate raw-read soft-factor adapter; it does not authorize a
production caller change or a biological qualification claim.

## Stopping rule

Run once, publish every row, do not tune weights from these artifacts, and do
not reinterpret the V21q or V21r biological results.
