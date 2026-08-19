# V21h plugin-opinion and merge-boundary findings

Issue: [#106](https://github.com/bioinfo-truth/helixatlas/issues/106)  
Follow-up: [#107](https://github.com/bioinfo-truth/helixatlas/issues/107)

## Decision

V21h is a completed, informative failed development step. The plugin/merge
architecture is retained, but the attempted equivalent-state expansion is not
retained in the final implementation. V19 remains production, V22 remains
blocked, and V21i must first construct a pair-independent path equivalence
class before paired-link can act as a contraction plugin.

The six consumed V21g genomes were never opened. Both V21h iterations used the
six earlier development genomes and the preregistered seed only.

## Architecture result

All eight frozen interface checks passed:

- every plugin evaluated the same immutable input revision;
- the merger emitted a certified subset of the input language;
- exhaustive four-base enumeration found no newly created path member;
- plugin order did not alter membership or state hashes;
- stale opinions were rejected;
- jointly contradictory hard opinions produced an explicit empty class;
- paired evidence provenance was retained;
- factor-set and minimum-witness inference used the common merge boundary.

The implementation keeps the existing `apply_constraint_plugins` public API,
but it now delegates to independent `publish_constraint_opinions` calls and one
`merge_constraint_opinions` barrier. Existing callers therefore gain the new
semantics without a breaking API change.

## Paired development results

| Endpoint | V21h1 merge boundary | V21h2 exact compression | Frozen gate |
|---|---:|---:|---:|
| Narrow correct recovery | 50.0% | 55.6% | descriptive |
| Narrow broken recovery | 16.7% | 22.2% | descriptive |
| Narrow delta | +33.3 pp | +33.3 pp | >=+5 pp |
| Wide correct recovery | 22.2% | 38.9% | descriptive |
| Wide broken recovery | 16.7% | 38.9% | descriptive |
| Wide delta | +5.6 pp | 0 pp | >=+5 pp |
| Negative contexts | 0 | 0 | 0 |
| No-target H1 | 0 | 0 | <=2% |
| Resource abstentions | 10/144 | 1/144 | 0 |
| Maximum cell runtime | 5.56 s | 27.32 s | <=10 s |
| Peak RSS | 0.365 GiB | 0.418 GiB | <2 GiB |
| Rank pruning / references / source reuse | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |

V21h1 passed the paired-effect, context, safety, runtime, and architecture
gates; only resource abstention failed. Its +5.6-point wide direction is an
encouraging development signal, not a new heldout estimate.

V21h2 then applied exact, non-ranked compression to raw offset potentials and
retained two-factor start relations. It removed nine of ten abstentions, but
the newly admitted explanations raised both correct and broken recovery. Wide
recovery tied at 38.9%, while the slowest cell reached 27.3 seconds. This is a
failed repair, not a threshold near miss. The experimental implementation is
preserved in Git commit `78896a2`; the final branch reverts it while retaining
the audit artifacts.

## Root cause

The decisive stage audit found that every positive truth was accepted before
the witness plugin because the input was `PathLanguage.unconstrained(360)`.
The minimum two-factor witness layer was therefore not merely reducing a
previously supported path class: it was supplying the first path-specific soft
factors and simultaneously serving as the H1 presence boundary.

That conflates two roles:

1. local reads, specific edges, overlap, quality, and coverage should establish
   the initial path equivalence class;
2. paired-link should only remove or partition explanations already in that
   class.

V21h2 confirms the consequence. Once more legacy witness states are admitted,
correct geometry improves, but accidental broken geometry improves just as
much. Additional state compression or a more permissive resource bound cannot
repair this semantic defect; it can only enumerate more explanations.

## Retained implementation

The final code retains:

- immutable, provenance-carrying `ConstraintOpinion` records;
- a single revision-checking `ConstraintMergeResult` barrier;
- additive-only plugin deltas that cannot remove prior evidence;
- canonical plugin ordering at merge;
- explicit empty/conflict behavior;
- factor-set audit records proving common input revisions and subset outputs;
- unit fixtures for order invariance, stale opinions, joint conflicts, and
  backward-compatible application semantics.

The failed offset/state compression is not retained because it regressed wide
discrimination and runtime despite being exact.

## Next boundary

[V21i / #107](https://github.com/bioinfo-truth/helixatlas/issues/107) will build
`E0` from the ungrouped read multiset with mate identities hidden. Correct and
broken pair permutations must produce the same `E0` hash. Paired-link will then
publish a compatibility opinion, and the merger must return
`E1 subset-of E0`. Narrow geometry may contract more than wide geometry, but
neither may create H1. Only after this development contract passes should a new
genome-disjoint requalification panel be designed.
