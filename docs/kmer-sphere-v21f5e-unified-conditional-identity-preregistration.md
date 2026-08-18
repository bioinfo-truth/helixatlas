# V21f5e unified conditional identity and scaffold challenge

Issue: https://github.com/bioinfo-truth/helixatlas/issues/88

## Question

Can the V21f5d paired-fragment language become a caller-facing identity object
without allowing coordinate-scaffold errors or an erroneous upstream H1 to turn
into a wrong unique strain identity?

## Design

The experimental unit is one physical paired-read set. The two revealed-label
V21f5d positives are paired blocks, each evaluated under four deterministic
within-unit scaffold conditions:

1. original frontier scaffold;
2. sparse internal substitutions every 13 bases, preserving both anchors;
3. swap of internal `[30,60)` and `[100,130)` blocks;
4. reversal of the internal `[20,140)` segment.

The perturbations use neither truth nor reference candidates. Sparse changes
test local coordinate robustness; swap and reversal are adversarial safety
challenges for graceful widening or abstention, not biological error models.

Six matched no-target, systematic-error, and chimera controls form a second
safety challenge. Their artifact status is deliberately flipped to H1 and the
best row with fragment evidence, if any, is marked eligible. This tests identity
containment after an upstream gate failure; it does not reinterpret these cells
as genuine H1 evidence.

## Caller contract

- Presence H0 or ambiguity remains a hard identity suppression gate.
- With a conditional result supplied, unique identity requires exactly one class
  whose every position is fixed and whose exact sequence hash is present.
- A non-singleton language is reported as `h1_conditional_path`, retaining its
  language hash, fixed segments, ambiguous intervals, unresolved intervals,
  path length, and compatible-fragment count.
- Malformed or geometry-unresolved conditional output abstains.
- Disagreement between an exact conditional path and an enumerated structural
  identity becomes `h1_identity_conflict`, never an arbitrary winner.
- Existing calls without a conditional input retain their prior top-level API
  and also receive the unified identity-object schema.

## Frozen endpoints

- Original wide and overlap languages contain truth; overlap is exact truth.
- Sparse perturbations preserve each original language hash exactly.
- Swap and reversal emit zero wrong exact identities.
- Six forced-H1 controls emit zero exact and zero unique identities.
- The original wide call is conditional; the original overlap call is unique;
  presence H0 suppresses both.
- Output is deterministic, reference candidate count is zero, and the full unit
  suite passes.

## Boundaries

This is a revealed-label paired mechanism experiment. It is not a fresh
generalization estimate, does not repair upstream proposal H0 misses, does not
enumerate coherent sphere walks inside wildcard intervals, does not model
arbitrary indel-length languages, and does not open the sealed V21g panel.
