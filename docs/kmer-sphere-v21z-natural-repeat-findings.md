# V21z natural genomic repeat phase quotient findings

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/126>

## Decision

**V21z does not pass its frozen gates.** The unchanged V21y
placement-conditioned disjunctive phase factor does not transfer cleanly to
natural exact repeats: four of the 26 frozen gates fail, on three of the six
natural loci, plus one resource-bound violation. This is a
revealed-development stress audit with a **negative outcome**; the decision is
`stop_for_algorithm_or_resource_review`. It is not a qualification and does
not change V19 or any prior frozen result.

## What was run

Exactly the preregistered design: the frozen six-genome natural-repeat source
contract, the unchanged V21t -> V21u -> V21y -> local Top-K pipeline, 8 arms x
6 loci = 48 design cells, two nested read-start jitter layouts (0/5) -> 96
evaluations, PE100 exact Q40 reads, insert 210 +/- 10 bp with a flat
symmetric-geometry control, top_k 16, phase weight 1.0, and the frozen gates
(phase mass <= 1.0, local space <= 32, queue <= 64, placement assignments <= 4,
per-arm <= 0.5 s, RSS < 2 GiB).

Every arm passed: per-molecule phase mass bound, one factor per informative
molecule, factors/relations evaluated exactly once, candidate carrier
unchanged, no upstream evidence rescored, no global hypothesis product,
matched paired/unlinked read multisets, unlinked phase abstention, redundant
information no false resolution, asymmetric/symmetric ambiguity preservation,
matched-major-only safety, equal-conflict preservation, and the exact
V21w/V21x/V21y regression replays. The audit took 0.0035 s per arm at peak and
0.36 GiB RSS; local hypothesis space peaked at 16 and queue at 11.

## Failed gates and their loci

| Gate | Failures | Locus | Nature |
| --- | --- | --- | --- |
| `all_requested_events_observable` | 6/96 rows | GCF_050209195.1 (Psychrobacillus) both jitters; GCF_028021195.1 (Cutibacterium) jitter 0 | truth assignment absent or ambiguous |
| `informative_opposite_geometry_converges` | 4/96 rows | same two loci; GCF_026250525.1 (Chondrinema) both jitters | truth rank 2 with a 3-way top tie |
| `placement_network_bounded` | 8/96 rows | GCF_003330865.1 (Streptomyces) | 9 read-placement assignments > frozen 4 |
| `unique_coordinate_phase_gain_exact` | 2/6 comparisons | the two observability-failed loci | gain 0.0/None instead of exactly +1.0 |

## Mechanism of the failures

**Natural extra path events.** On Psychrobacillus (both jitters) and
Cutibacterium (jitter 0), the controlled mutations did create their four
truth events, but the natural spacer and downstream-margin sequence produced
two additional path events whose alternatives match neither the major nor the
truth walk. The frozen truth-assignment rule then reports the assignment
absent, so those arms cannot be evaluated. The V21y synthetic fixtures were
constructed to be aperiodic at k=20 and never produced such extra events;
natural sequence is not, and the read-window placement is sensitive to the
5 bp jitter (Cutibacterium passes at jitter 5 and fails at jitter 0).

**Phase convergence failure.** On Chondrinema (both jitters), two independent
molecules with opposite-geometry unique mates do not make the both-copy truth
uniquely best: the truth ranks second with a three-way tie at the top
(margin 0.0). The disjunctive factor contributes its single unit of mass, but
the natural event structure leaves two competitor hypotheses tied with the
truth.

**Placement resource bound.** On Streptomyces, the natural carrier produces up
to 9 read-placement network assignments, exceeding the V21y fixture-derived
frozen bound of 4. The representation stays correct on that locus (truth rank
1, single tie), but the resource envelope borrowed from synthetic fixtures does
not transfer.

Three loci pass the informative gate robustly: GCF_049674955.1
(Sphaerisporangium, margin 2.62), GCF_023983615.1 ([Phormidium], margin 2.10),
and GCF_028021195.1 (Cutibacterium, margin 2.43 at jitter 5). Streptomyces
passes it only marginally (margin 2.6e-5).

## Invariants held everywhere

Per-molecule phase mass <= 1.0, factor evaluation once, relation evaluation
once, candidate carrier unchanged, no upstream rescoring, no global
hypothesis/placement product, unlinked arms publish zero factors, redundant
information never falsely resolves, matched major-only arms emit zero
alternate events, and V21w (+1/+4 margins), V21x (72/24), and V21y (25/25
checks) regressions are exact.

## Roadmap meaning

V21z is the first natural-repeat boundary result for the quotient
representation: **the V21y semantics do not yet generalize to natural repeat
structure as frozen.** Three concrete remediation boundaries are now on the
table, each requiring a fresh preregistered design before implementation:

1. natural extra path events: make path-event construction robust to
   non-truth bubbles on natural sequence (e.g., explicit read-supported event
   scoping), rather than threshold tuning;
2. phase convergence: re-derive the informative-molecule design for natural
   carriers where the repeat copies are not perfectly mirrored by fixture
   geometry;
3. resource envelope: re-derive placement-network bounds from natural
   carriers instead of borrowing synthetic-fixture numbers.

V19 remains the production baseline; no prior frozen result is changed; the
revealed V21z panel is development material and is not reused as a fresh
holdout.
