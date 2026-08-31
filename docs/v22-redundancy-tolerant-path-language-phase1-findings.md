# V22 Phase 1 — divergence disambiguation findings

Issue: https://github.com/bioinfo-truth/helixatlas/issues/126
Preregistration: `v22-redundancy-tolerant-path-language-preregistration.md`
Runner: `kmer_sphere_v22_phase1.py`
Result: `results/kmer_sphere_v22_phase1.json`
Status: revealed-development, **not** a qualification. `qualification_claimed: false`.

## What was run

Phase 1 = family A (controlled minimal-molecule arms) on the frozen six
V21z.2 natural carriers, reusing the geometry-faithful materializer from the
V21z geometry diagnostic. For each carrier we build the genome-wide occurrence
index, then apply `classify_read` (divergence disambiguation) to the
major-only arm and the four controlled mutation events.

Three mechanism gates are verified here; G4 (junction LLR), G7 (invariants)
and G8 (resource envelope) are re-stated from the frozen geometry diagnostic /
preregistration and are not recomputed in this runner.

## Gate results

| Gate | Result |
| --- | --- |
| G2 major-only sequence-event count = 0 | **pass** — 0 case-1/3 windows for every major-only read at jitter 0 and 5 |
| G3 controlled-event classification | **pass** — all 24 events carry a case label |
| G6 unique replacement oriented-unique | **pass** — forward μ=1 for all six carriers |

`passed: true`.

## Controlled-event classification per carrier (jitter 0)

| Carrier | e1 | e2 | e3 | e4 |
| --- | --- | --- | --- | --- |
| GCF_030295935.1 Thalassotalea | case-3 (μ=2) | case-3 (μ=3) | case-3 (μ=2) | case-3 (μ=3) |
| GCF_000022565.1 Acidobacterium | case-3 (μ=2) | case-1 (μ=1) | case-3 (μ=2) | case-1 (μ=1) |
| GCF_037482225.1 [Mycoplasma] | case-3 (μ=2) | case-3 (μ=2) | case-3 (μ=2) | case-3 (μ=2) |
| GCF_947251945.1 Wolbachia | case-3 (μ=2) | case-3 (μ=2) | case-3 (μ=2) | case-3 (μ=2) |
| GCF_014524565.1 Croceimicrobium | case-3 (μ=2) | case-1 (μ=1) | case-3 (μ=2) | case-3 (μ=3) |
| GCF_001687625.2 Planococcus | case-3 (μ=3) | case-3 (μ=2) | case-3 (μ=3) | case-3 (μ=2) |

21 of 24 controlled events are case-3 (multi-coordinate, μ≥2); 3 are case-1
(unique-coordinate, μ=1): Acidobacterium e2/e4 and Croceimicrobium e2. This is
the redundancy-tolerant classification the V22 semantics was designed for: the
natural carriers' internal repeats place most designed mutations in μ≥2
neighbourhoods, and the classifier reports them as multi-coordinate variants
rather than forcing a wrong unique coordinate.

## Orientation resolution (the substantive finding of this phase)

The pipeline walks **both mates in the forward orientation**. In
`helixatlas_path/raw_read_soft_factors.py`, `_oriented_reads` emits
`("r2", reverse_complement(pair.r2.upper()), pair.q2[::-1])` — it
reverse-complements the stored R2 a second time, undoing the reverse-complement
applied at materialization. R1 and R2 therefore both contribute the template's
forward k-mers, and the sphere automaton (`sphere_automaton.py`) contains no
reverse-complement / strand state of its own.

Consequences for the frozen semantics:

- A read's placement multiplicity is the **forward occurrence count** of its
  literal. A unique forward k-mer has forward μ=1; its reverse complement is a
  distinct literal that a forward-walked read never queries.
- **G6 "μ=1 in both strands"** therefore reduces operationally to **forward
  μ=1**. The earlier check that also required `RC(kmer)` to occur exactly once
  was wrong: a single-strand assembly does not contain the reverse-complement
  locus at all, so `RC(kmer)` has forward count 0, not 1. Under the corrected
  reading all six carriers pass, consistent with the freeze-time selection rule
  (a unique replacement is forward-unique).
- **G1 "both K and RC(K) recorded"** is satisfied by the forward index in the
  query sense (`oriented_count(kmer) = index[K] + index[RC(K)]`), but note the
  forward index of a single-strand assembly contains only the forward strand's
  literals. The glossary phrasing "正链+反链两方向" (`max multiplicity` and
  `sphere node` entries) should be reconciled with the forward-walk convention;
  see the open item below.

## Open item for owner confirmation

The glossary entries `sphere node` ("正链 `K` 与反链 `RC(K)` 是两个不同状态")
and `max multiplicity` ("正链+反链两方向") describe an oriented (double-strand)
index, whereas the current `_oriented_reads`/`sphere_automaton` implementation
collapses both mates onto the forward strand. For the direct-repeat carriers in
this audit the distinction is immaterial (direct repeats are same-strand and are
captured by forward μ; inverted repeats were measured at ~0–2% in the frozen
probes), but the wording and the implementation should be brought into line
before V22 qualification. This is a terminology/semantics clarification and is
left for explicit owner confirmation rather than edited here.

## Fixture/audit fixes recorded

1. G2 read→position mapping: each of the two major-only pairs now contributes
   only its own R1/R2 positions (near pair → near_r1/near_r2, far pair →
   far_r1/far_r2). The previous version applied all four positions to every
   pair, inflating the sequence-event count.
2. R2 handed to `classify_read` as `reverse_complement(pair.r2)` to match the
   pipeline's forward walk.
3. G6 relaxed to forward μ=1 per the orientation resolution above.
