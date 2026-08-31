# V22 redundancy-tolerant natural-repeat PathLanguage preregistration

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/126> (design successor
to the V21z / V21z.2 line)

Status: **frozen before outcomes.** Structural values were confirmed by the
owner and are part of the freeze; no outcome has been generated.

## 1. Question and inference boundary

Does a redundancy-tolerant PathLanguage/event semantics — an oriented occurrence
index, a divergence disambiguation, and flow-based copy number —
correctly represent and resolve natural exact-repeat loci, including the
fine-grained k-mer redundancy that defeated V21z.2?

This is a **development mechanism audit**, not a qualification and not
production. A pass means the representation semantics are sound on natural
loci; it does not authorize V23, replace V19, or claim general
copy-number/assembly performance.

## 2. What V22 replaces and why

V21z.2's four failed gates traced to a PathLanguage-level assumption: an aperiodic
PathLanguage with unique flanks. Natural loci are 29-70% k-mer redundant
(max multiplicity 3), so:

| V21z.2 failed gate | V22 replacement |
| --- | --- |
| matched_major_only_safe | zero *sequence* events; placement ambiguity is multiplicity, not an event |
| all_requested_events_observable | observability defined per occurrence-lifted placement; multi-coordinate variants reported present, not absent |
| informative_opposite_geometry_converges | junction-geometry placement LLR (one fragment, decisive) |
| unique_coordinate_phased_truth_unique | unique replacement must be oriented-unique (μ=1 both strands); else declared data-limited |

The frozen design is `docs/v22-redundancy-tolerant-path-language-design.md`. The four
prototypes (`results/kmer_sphere_v22_*.json`) establish the evidence for every
gate value below.

## 3. Frozen design (summary)

- **occurrence index**: `k-mer -> [positions]`, built in **oriented k-mer
  space** (both `K` and `RC(K)` are indexed).
- **segment decomposition**: maximal runs of equal multiplicity.
- **occurrence-lifted placement**: `placement = (pathlet, occurrence_index,
  offset)`; a read's placement domain has size equal to its multiplicity.
- **divergence disambiguation** per mismatch window:
  1. unique-coordinate sequence variant (all window k-mers μ=1);
  2. placement ambiguity (read equals PathLanguage at some occurrence, μ≥2);
  3. multi-coordinate variant (differs from every occurrence, μ≥2).
- **sphere flow**: sphere per-distinct-k-mer read-traversal
  count, ratioed to the interior-unique reference.

## 4. Frozen panel

Reuse the six V21z.2 natural loci (revealed development material). A
future qualification requires a fresh panel; this audit does not.

## 5. Frozen data generation

Two arm families:

- **A. Controlled minimal-molecule arms** (as V21z.2, 8 arms, PE100 exact Q40,
  insert 210±10, flat symmetric control, jitter 0/5). Event positions are
  chosen by the occurrence index at freeze time: each controlled event is
  placed at a μ=1 position when one exists, and at a μ≥2 position is
  explicitly declared a case-3 (multi-coordinate) event.
- **B. Flow arms**: tiled reads at frozen depth 20 over the PathLanguage, for
  copy-number inference. Depth 5 and 10 are also evaluated to verify the
  abstention boundary, but only depth 20 is gated.

The two families run as **two sequential phases**: Phase 1 = family A
(divergence disambiguation + junction placement + phase); Phase 2 = family B
(sphere flow → copy number), entered only after Phase 1 passes. Phase 1 uses
deterministic junction placement (no sampling depth); Phase 2 may include a
depth-3 tiled arm to test realistic low-depth junction sampling.

## 6. Frozen gates

**G1 — oriented index correctness.** Every PathLanguage k-mer has both `K` and
`RC(K)` recorded; palindromic k-mers are tracked separately.

**G2 — major-only sequence-event count = 0.** With no designed mutation, the
classifier emits zero case-1 events; every reported path event is case-2 with
window k-mers μ≥2.

**G3 — controlled-event observability.** Each case-1 controlled event has a
unique truth assignment. Each case-3 event is reported present with a
placement domain of size μ, never "absent".

**G4 — junction placement LLR.** For the informative arm, a single
junction-spanning fragment resolves placement with insert-geometry LLR
`(copy2_rel − 100)² / 200 ≥ 20` for all six loci.

**G5 — sphere flow → copy number.** At depth 20, sphere flow recovers the
local copy number for every segment ≥ 24 bp, using the depth×length-aware
tolerance `round only when |R−m| > 2·std(R)`. At depth 5 and 10, segments where
`|R−m| ≤ 2·std(R)` must abstain (report a copy-number range), never force a
wrong integer.

**G6 — unique replacement oriented-unique.** The unique-coordinate control's
replacement segment is μ=1 in both strands (verified at freeze time); a locus
with no such segment has its unique-coordinate arm declared data-limited, not
failed.

**G7 — retained invariants.** Per-molecule phase mass ≤ 1; factor/relation
evaluated exactly once; candidate PathLanguage unchanged; no global hypothesis or
placement product; no upstream rescoring; unlinked abstains; redundant
information never falsely resolves; asymmetric/symmetric ambiguity preserved;
equal-conflict preserved; V21w/V21x/V21y regressions exact.

**G8 — resource envelope.**
- placement-network ≤ `2 · reads_per_arm · max multiplicity + 2` (reads_per_arm
  = 4; max multiplicity 2 or 3 → 18 or 26);
- local space ≤ `2^(max event count)` (max event count = 4 informative / 2
  single → 16 / 4);
- queue ≤ `2 · local space`;
- safety ceilings (not structural): per-arm ≤ 1.0 s, RSS < 2 GiB.

## 7. Freeze-before-outcome quantities

1. `max multiplicity` per locus (from the oriented occurrence index).
2. event criterion: μ=1 + replication/quality floor.
3. flow tolerance: depth×length-aware, `2·std(R)` rounding guard, interior-unique
   reference.
4. junction sampling: Phase 1 deterministic (no depth); Phase 2 optional
   depth-3 tiled arm (≥ 95% chance of one junction fragment).
5. local bounds: G8 formulas.

## 8. Stopping rule and amendment

Freeze the panel, index, event positions, depths, tolerances, and all gates
before any outcome. Run once; publish every failed gate without changing the
panel, classifier, thresholds, depths, or exclusions. Fixture or audit defects
may be fixed transparently with an amendment recorded before the accepted
replay.

## 9. Deliverables

- this preregistration;
- occurrence-index and divergence-disambiguation classifier implementation;
- sphere-flow → copy-number inference with depth×length tolerance;
- reproducible runner, machine-readable result, targeted and regression tests;
- findings report.

## 10. Resolved decisions

- G8 uses structural formulas (placement `2·reads·max multiplicity+2`, space
  `2^(max event count)`, queue `2·space`) with 1 s / 2 GiB safety ceilings;
- flow gated depth 20, with depth 5/10 as the abstention boundary;
- junction sampling is deterministic in Phase 1; an optional depth-3 arm lives
  in Phase 2;
- family A and family B run as two sequential phases.
