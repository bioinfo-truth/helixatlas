# V22 Phase 3 — depth-3 junction arm + reusable sphere-flow module

Issue: https://github.com/bioinfo-truth/helixatlas/issues/126
Preregistration: `v22-redundancy-tolerant-path-language-preregistration.md`
Runners: `kmer_sphere_v22_phase3_junction.py` (depth-3 arm)
Module: `helixatlas_path/sphere_flow.py` (reusable inference)
Result: `results/kmer_sphere_v22_phase3_junction.json`
Status: revealed-development, **not** a qualification. `qualification_claimed: false`.

## Part A — depth-3 tiled junction arm

Two frozen claims are verified per locus:

| Claim | Result |
| --- | --- |
| G4 — a single junction-spanning fragment has insert-geometry LLR `(copy2_rel−100)²/200 ≥ 20` | **pass** — 233.3 … 2790.0 for all six loci |
| depth-3 sampling — ≥ 95% chance of at least one junction-crossing fragment | **pass** — 100% for all six loci (3 fragments/position, 400 seeds) |

`passed: true`.

### The loose vs tight junction fragment — recorded, not hidden

![loose vs tight junction windows](../results/kmer_sphere_v22_junction_windows.png)

The runner distinguishes two classes that the frozen wording collapses into
"junction fragment":

- **junction-crossing (loose)**: the 210 bp insert contains a copy/flank
  junction. Expected ≈ 3 per junction at depth 3, hence the ≥ 95% (observed
  100%).
- **placement-resolving (tight)**: R1 lies fully in the copy and R2 fully in
  the downstream flank (`s ∈ [J−110, J−100]`). This is the fragment G4's LLR
  actually describes. Its depth-3 expectation is **0.36–0.44** fragments per
  locus (≈ 30–36% chance of ≥ 1), *not* ≥ 95%.

Consequence: the frozen "≥ 95% chance of one junction fragment" holds for
*junction coverage*, but **placement resolution at depth 3 is not ≥ 95%** — a
single placement-resolving fragment is expected only about one time in three
loci. Depth 3 therefore samples the junction reliably, but the deterministic
Phase-1 near/far arms (which pin the placement-resolving fragment exactly) are
still what make placement decisive at low depth; a fully random depth-3 arm
alone would frequently lack the resolving fragment. This gap is a data-limited
property of the design, not a gate failure.

## Part B — reusable sphere-flow inference module

The Phase 2 flow logic is extracted into `helixatlas_path/sphere_flow.py`:

- `round_unambiguous` — the owner-confirmed G5 guard (unchanged);
- `local_multiplicity` / `genome_multiplicity` / `simulate_flow` /
  `interior_unique_kmers` / `reference_flow` — the flow-measurement primitives;
- `infer_segments` — per-segment copy-number inference from pre-measured flow
  (the production entry point; a real-read flow counter can replace the
  simulation);
- `infer_copy_number` — end-to-end tiled reference (depth, seeds).

`kmer_sphere_v22_phase2.py` now imports these from the module (behavior
unchanged; G5 still passes). `tests/test_sphere_flow.py` grew to 10 tests,
including an end-to-end `infer_copy_number` recovering a synthetic 2× motif.

## Not done (explicitly out of scope)

- Wiring the module into a production caller is **not** performed: the V19
  production caller is frozen, and mixing V22 research inference into it would
  conflate the development pass with qualification. The module's `infer_segments`
  API is the integration-ready surface; actual caller wiring is a separate
  production decision.
- The depth-3 arm is random-tiled; the deterministic near/far placement (Phase 1)
  remains the decisive low-depth placement mechanism.
