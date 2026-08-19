# V21f6g preregistration: source-disjoint long-path calibration

Issue: [#35](https://github.com/bioinfo-truth/helixatlas/issues/35)

## Purpose and disclosed pilot

V21f6g tests whether the V21f6f matching representation repairs the V21f3
long-path failure without opening the six reserved V21g genomes. V21f3 reported
9.7% long exact recovery, a -1.3 percentage-point correct-minus-broken effect,
and 70.4% no-target false alternates.

Before this contract was frozen, a mechanism pilot inspected the first technical
seed and one seed-1506 cell. On five donor-context genome units from seed
2026081505, correct links formed a multi-factor source-disjoint matching in 3/5
units and broken links in 1/5. These cells are disclosed development observations
and are excluded from the locked run. The locked run uses only technical seed
2026081507.

## Fixed design

The independent unit is the source genome. The six V21b development genomes and
their three frozen loci are used; locus and context are nested. All six
`reserved_heldout` genomes remain sealed.

The locked slice is the 360 bp V21f3 path (`120:480`), PE150, dominant depth 10x,
alternate depth 4x, error rate 0.002, and `gapped_narrow` insert distribution
420 +/- 15 bp. It includes substitution, tandem-repeat, and donor-segment loci,
two-strain and no-target samples, and technical seed 2026081507. Correct links
are paired with the frozen R2-rotation broken-link control on identical read
multisets.

The unchanged V21f3 short caller supplies the short-path non-regression endpoint;
its result and configuration hashes are locked.

## Locked caller

1. Build quality-aware pairwise pathlet proposals after global exact-duplicate
   collapse. Placement models are constructed once per cell and reused.
2. Enumerate every maximal proposal subset that is a physical-molecule matching
   and is connected by possible sphere-path overlap.
3. Infer one bounded joint path equivalence per matching.
4. Return the outer union across matchings. Matching weights are never summed.
5. Emit long-path H1 evidence only when a matching contains at least two factors.
   A single pairwise factor remains diagnostic soft evidence, not presence.
6. Any pair, candidate-state, factor, subset, matching, or inference overflow is
   an explicit resource abstention. No top-ranked truncation is allowed.

Caller input excludes truth sequence, source label, sample type, observability,
fragment origin, and reference candidates.

## Frozen gates

All gates are conjunctive:

- frozen short genome-macro exact recovery at least 0.80;
- frozen short non-repeat exact recovery equals 1.00;
- frozen short no-target false alternate rate at most 0.02;
- long correct-link genome-macro truth-containing H1 recovery at least 0.10;
- long correct-minus-broken genome-macro recovery at least 0.05;
- correct-link recovery is not below broken links in any context;
- correct-link no-target H1 rate at most 0.02;
- zero wrong exact sequences, molecule-reuse violations, rank pruning, and
  reference candidates;
- no resource-bound outcome, peak RSS below 2 GiB, and maximum cell runtime below
  10 seconds;
- source artifacts remain unchanged and reserved V21g genomes remain sealed.

Passing closes #35 and authorizes a separately frozen V21g contract. Failure is
retained without threshold repair and V21g remains sealed.
