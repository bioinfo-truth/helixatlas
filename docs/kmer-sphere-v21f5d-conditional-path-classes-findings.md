# V21f5d conditional path-class findings

Issue: https://github.com/bioinfo-truth/helixatlas/issues/86

Result: `results/kmer_sphere_v21f5d_conditional_path_classes.json`

## Result

All preregistered mechanism gates passed. The result supports the revised
inference order: construct the equivalence class implied by paired fragments
first, then report a unique strain path only when that class has one member.

```mermaid
flowchart LR
    A[artifact-eligible H1] --> B[ordered mate pathlets]
    B --> C[paired insert constraints]
    C --> D[quality-weighted allowed bases]
    D -->|all positions fixed| E[exact path]
    D -->|gaps or ties remain| F[conditional path class]
```

| Cell | Compatible fragments | Fixed internal bases | Ambiguous | Unresolved | Outcome |
|---|---:|---:|---:|---:|---|
| 420 bp wide insert | 2 | 58/120 | 12 | 50 | truth-compatible conditional class |
| 220 bp overlap insert | 3 | 120/120 | 0 | 0 | exact truth sequence |
| six matched controls | 0 classes | — | — | — | no identity emitted |

The 40 entrance/exit anchor bases are additional to the internal counts.

## Key attribution

The wide-insert failure was partly representational, not a lack of paired-read
information. The prior presence scorer inferred only 80 bp on either side of a
160 bp local path, yielding a 320 bp target that cannot physically contain a
420 bp fragment. Its three alternate-supporting observations were consequently
classified as one-mate placements. Extending only through observed sphere
k-mers recovered 215 bp left and 207 bp right flanks; two independent H1
molecules then had compatible pair geometry.

Their ordered mate paths and Phred-weighted overlap fixed 58 internal bases.
The remaining 50 unknown and 12 ambiguous positions were retained explicitly,
so the caller did not copy unobserved bases from the frontier scaffold. The
revealed truth belonged to this language.

The overlap case is stronger. Although the prior exact-path observability audit
classified it as path-unobservable, three compatible paired fragments supplied
replicated raw pathlets at every internal coordinate. Their consensus recovered
the exact 160 bp truth. Thus the former definition measured whether the graph
frontier already contained truth, not whether the original paired observations
could determine truth after denoising and coordinate projection.

## Safety interpretation

All six matched no-target, systematic-error, and chimera cells emitted zero
conditional classes. This follows the intended separation of concerns: the new
identity layer consumes only artifact-eligible H1 evidence and cannot turn a
presence H0 or artifact-ambiguous state into a strain identity. The test used no
reference candidate sequences, was deterministic, and preserved exact-duplicate
molecule collapse.

This control result does not independently estimate the specificity of the
conditional representation after a false-positive H1, because none of these
controls passed H1. Such a challenge belongs in a later adversarial test.

## Boundaries

This was a revealed-label, two-positive mechanism test, not a population-level
generalization estimate. The current language is an equal-length Cartesian set
of allowed bases augmented with ordered observed pathlets and fragment
constraints. It does not yet enumerate every coherent sphere walk through an
unknown interval, model indel-length alternatives, or rescue the two wide cells
whose proposal stage remained H0. The sealed V21g panel was not opened.

## Next step

Integrate the conditional class into the caller-facing identity object so exact
and unresolved outputs share one schema. Separately, audit proposal-stage H0
misses using the longer observed flank and raw mate pathlets. Only after those
interfaces are stable should a fresh, broader short-read panel estimate recovery
and false-identity rates.
