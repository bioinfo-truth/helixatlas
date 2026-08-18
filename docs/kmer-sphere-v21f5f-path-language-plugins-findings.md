# V21f5f PathLanguage constraint-plugin findings

Issue: https://github.com/bioinfo-truth/helixatlas/issues/90

Result: `results/kmer_sphere_v21f5f_path_language_plugins.json`

## Result

All preregistered gates passed. HelixAtlas now has an immutable `PathLanguage`
as the primary identity state and a constraint-plugin interface for denoised
bases, ordered short-read pathlets, paired-fragment intervals, soft likelihoods,
references, and long reads.

```mermaid
flowchart LR
    L[PathLanguage] --> B[hard base plugin]
    B --> P[ordered pathlet plugin]
    P --> F[fragment interval plugin]
    F --> S[soft evidence plugin]
    S --> R[reference or long-read plugin]
    R --> O{language state}
    O -->|one member| E[exact identity]
    O -->|multiple members| C[conditional identity]
    O -->|empty| X[conflict + abstention]
```

## Algebraic contract

Three synthetic plugins were applied in all six orders. Both the membership hash
and the complete semantic-state hash were identical in every order. Applying all
three plugins a second time changed neither hash and reported zero semantic
changes.

The implementation separates three notions:

- `membership_sha256`: which paths and relational constraints remain admissible;
- `state_sha256`: membership plus soft evidence and reference priors;
- provenance: the actual application order and before/after hashes, excluded from
  semantic hashes but retained for audit.

This permits a future scheduler to run cheap, selective plugins first without
changing the result. Reusing a `constraint_id` with different content raises an
error, preventing configuration drift from masquerading as an idempotent replay.

## Conflict behavior

Contradictory hard base constraints produced an explicit empty language containing
both constraint IDs. Passing that language to the V21f5e caller yielded
`h1_identity_ambiguous`, not a selected winner. A closed reference and an
incompatible hard long-read pathlet likewise produced an empty language with both
evidence IDs.

The reported IDs are an auditable conflict set. The kernel does not yet guarantee
that the set is a mathematically minimal unsatisfiable core.

## Reference and long-read extension

- An open-world reference changed state/provenance but left membership unchanged.
  Novel paths therefore remain admissible.
- A closed-world two-path panel intersected with one hard base constraint and
  converged to one declared reference path.
- A compatible hard long read converged to the same exact path.
- An incompatible long read exposed a reference conflict rather than being silently
  overridden.

These are synthetic interface contracts, not a long-read or reference performance
benchmark.

## Biological behavior-preserving replay

The V21f5d classes were decomposed into three plugins: denoised allowed bases,
ordered paired pathlets plus fragment intervals, and quality-likelihood metadata.
Every plugin order was evaluated for each read set.

| Unit | Orders | Status | Internal fixed bases | Truth | Caller output |
|---|---:|---|---:|---|---|
| 420 bp wide | 6 | conditional | 58/120 | retained | `h1_conditional_path` |
| 220 bp overlap | 6 | exact | 120/120 | exact | `h1_unique_path` |

Both units preserved their complete allowed-base language, membership/state hashes
were order invariant, repeated application changed nothing, and biological
reference candidate count was zero. Thus the architecture refactor did not claim
an algorithmic gain or alter the established V21f5d/e conclusions.

## What the plugin abstraction now means

Evidence is no longer required to return a ranked sequence. A plugin may instead:

- intersect hard base membership;
- retain an ordered pathlet or paired distance relation;
- add a soft likelihood term without deleting paths;
- introduce an optional reference prior;
- declare a closed-world reference panel;
- add a hard long-read bridge;
- or expose a conflict that forces abstention.

The resulting language serializes directly into the existing V21f5e conditional
identity contract, so exact, conditional, conflict, and abstention states share one
caller interface.

## Boundary and next step

The current kernel is equal-length and its fragment intervals are stored as
relational constraints; it does not yet solve arbitrary graph walks or variable
lengths from those intervals. Open-world reference terms are recorded but not yet
used by a probabilistic scheduler.

Crucially, V21f5f does not rescue the two proposal-stage H0 misses. Direct audit
showed that extending the old scoring flank alone leaves both H0 because their
path is absent from the frontier. The next step is a candidate-free discovery
plugin that extracts residual paired pathlets before complete path enumeration,
adds them to `PathLanguage`, and lets fragment constraints bridge unobserved
interiors. V21g remained sealed.
