# V22 Phase 2 — sphere flow → copy number findings

Issue: https://github.com/bioinfo-truth/helixatlas/issues/126
Preregistration: `v22-redundancy-tolerant-path-language-preregistration.md`
Runner: `kmer_sphere_v22_phase2.py`
Result: `results/kmer_sphere_v22_phase2.json`
Status: revealed-development, **not** a qualification. `qualification_claimed: false`.

## What was run

Phase 2 = family B (flow arms). For each of the six frozen V21z.2 natural
carriers we build the PathLanguage window, decompose it into maximal runs of
equal **local** multiplicity (segments ≥ 24 bp), then tile reads at depth
5/10/20 (8 seeds each) and measure **collapsed-graph read-traversal flow** per
distinct k-mer — not per-coordinate coverage. The flow ratio
`R = flow(segment k-mer) / flow(interior-unique reference k-mer)` recovers the
segment's local copy number `m`.

Two fidelity notes recorded before outcome:

1. Reads are tiled in **contig coordinates** with a read-length margin so
   boundary k-mers stay fully covered (an earlier window-only tiling biased
   boundary μ=1 segments low, R≈0.08).
2. The reference is the mean flow of k-mers that are μ=1 locally **and**
   genome-wide (a genome-wide repeated k-mer would otherwise contaminate the
   1× baseline).

## Tolerance semantics (owner-confirmed)

The frozen G5 formula "整数化只在 `|R−m| > 2·std(R)` 时做" is read as the
**unambiguous-rounding guard**: commit `round(R)` only when `R` is more than
`2·std(R)` away from **every other integer**; otherwise abstain and report a
copy-number range. The literal one-sided reading contradicts the depth-20
recovery claim (it abstains on the accurate segments) and the naive inverted
reading forces wrong integers at depth 5. The guard is now
`helixatlas_path/sphere_flow.py::round_unambiguous` and the glossary entry
`depth × segment-length tolerance` records this reading.

## Gate result

G5 **passes** under the unambiguous-rounding guard.

| Check | Result |
| --- | --- |
| depth 20 estimate correct (`round(R)==m` for every segment ≥ 24 bp) | **pass** — 95/95 segments across six carriers |
| never force a wrong integer (0 wrong commits at any depth) | **pass** — 0 wrong commits at depth 5/10/20 |
| depth 5/10 wrong segments abstained | **pass** — every segment with `round(R)!=m` is abstained |

Depth 10 also recovers 95/95. Depth 5 is the abstention boundary: 9 segments
mis-round (Mycoplasma 2, Planococcus 7) and the guard abstains on exactly
those 9.

## Where the guard abstains (the tolerance doing its job)

The 9 depth-5 mis-rounding segments, and the 4 Planococcus depth-20
abstentions, are all **close repeats** (`occurrence distance < read length`,
Planococcus spacer 85 and the Mycoplasma repeat). A single read then covers two
copies and the collapsed `set()` traversal counts the distinct k-mer once, so
`R` is systematically biased and sits between two integers; the guard reports a
range instead of a wrong integer. This is the "compact locus" edge case the
frozen design called out (`design.md` §2.4) and is now handled explicitly.

## Deliverables

- `helixatlas_path/sphere_flow.py` — `round_unambiguous` (the confirmed guard);
- `tests/test_sphere_flow.py` — regression tests (pass);
- `kmer_sphere_v22_phase2.py` + `results/kmer_sphere_v22_phase2.json`.

## Not yet done (Phase 3, out of this audit)

- Depth-3 tiled junction arm (Phase 2 optional arm in the prereg) is not run;
- a reusable sphere-flow inference module and its integration with the caller
  are follow-up production work, not part of this revealed-development gate.
