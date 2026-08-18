# V21f5e unified conditional identity findings

Issue: https://github.com/bioinfo-truth/helixatlas/issues/88

Result: `results/kmer_sphere_v21f5e_unified_conditional_identity.json`

## Result

All preregistered endpoints passed. The caller now has one identity-object
schema for exact paths, conditional path languages, enumerated equivalence
classes, path sets, conflicts, and abstentions. Presence remains a hard outer
gate; conditional evidence cannot leak identity through H0 or presence
ambiguity.

```mermaid
flowchart LR
    P[presence H1] --> C{conditional identity}
    C -->|one exact class| U[h1 unique path]
    C -->|one or more non-singleton languages| L[h1 conditional path]
    C -->|geometry or schema incomplete| A[h1 identity abstention]
    C -->|disagrees with enumerated identity| X[h1 identity conflict]
    H[presence H0 or ambiguous] --> N[no identity]
```

## Paired scaffold challenge

The same physical reads were reused within each scaffold condition, so every
comparison is paired at the read-set level.

| Read set | Original | Sparse substitutions | Block swap | Internal reverse |
|---|---|---|---|---|
| 420 bp wide | truth-compatible conditional | identical language hash | abstain | abstain |
| 220 bp overlap | exact truth | identical language hash | truth-compatible conditional | abstain |

Across the four severe scaffold runs, wrong exact identities were zero. Sparse
substitution changed neither language hash. Thus the tested perturbations had a
safe direction: a scaffold error could preserve the result, widen its language,
or remove reportable geometry, but did not increase resolution toward an
incorrect unique path.

This is an observed property of these paired challenges, not a general proof of
monotonicity for every possible scaffold.

## Caller behavior

- The original wide case is `h1_conditional_path`. Its caller object retains the
  language hash, fixed segments, ambiguous and unresolved intervals, path length,
  and compatible-fragment count without reporting a sequence hash as unique.
- The original overlap case is `h1_unique_path`, sourced from one exact
  paired-fragment language.
- Supplying either identity object behind presence H0 emits no identity.
- A malformed exact class, multiple exact classes, or unresolved geometry
  abstains.
- An exact conditional path that disagrees with an enumerated structural identity
  becomes `h1_identity_conflict`; neither side is selected automatically.
- Existing structural calls remain available when no conditional input is passed
  and now populate the same identity-object schema.

## Forced-H1 safety challenge

All six matched controls had their upstream status deliberately changed to H1.
They produced zero exact classes and zero unique caller identities. Five
abstained. The prior wide systematic-cycle-error control formed one conditional
language, but did not become a unique strain.

That conditional control is an important boundary: the identity layer can
contain a false H1 by refusing unwarranted uniqueness, but it cannot repair a
false presence decision. Correlated-cycle suppression and other upstream
presence checks remain necessary.

## Counts

- 2 paired positive read sets;
- 8 scaffold-condition runs;
- 2 exact, 3 conditional, and 3 geometry-unresolved results;
- 6 forced-H1 matched controls;
- 0 severe-scaffold wrong exact identities;
- 0 forced-control exact or unique identities;
- 0 reference candidates;
- deterministic replay passed.

## Interpretation and boundary

V21f5e establishes the caller contract needed for class-first inference. It no
longer treats uncertainty as an after-the-fact downgrade: exactness is a property
of the returned language itself. The most useful safety invariant is now explicit:
only one fully fixed conditional class may produce a unique path.

This was a small revealed-label mechanism test. It does not estimate population
performance, validate arbitrary scaffold errors, repair proposal-stage H0 misses,
enumerate coherent sphere walks through wildcard intervals, or model variable
path lengths. V21g remained sealed.

## Next step

The next short-read bottleneck is upstream: two wide-insert cells still remain H0
because the proposal stage does not use the longer paired-fragment flank. A
focused follow-up should make proposal generation consume the same extended
observed pathlets, while preserving the V21f5e caller contract as its safety gate.
