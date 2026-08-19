# V21g preregistration: one-time genome-disjoint qualification

Issue: [#24](https://github.com/bioinfo-truth/helixatlas/issues/24)

## Decision boundary

V21f6i passed the frozen development calibration and closed #35. This contract
therefore authorizes exactly one reveal of the six V21b `reserved_heldout`
genomes. Code, source hashes, simulator parameters, technical seeds, endpoints,
controls, and gates are fixed before any reserved sequence is loaded. A failed
gate is retained without threshold repair; it keeps V19 as the production
baseline and V22 blocked.

The independent unit is the source genome. Loci, contexts, geometries, and
technical seeds are nested observations. Complete-observability and natural
sampling are reported separately.

## Frozen endpoints

The exact-identity co-primary endpoint uses the unchanged V21f3 short caller on
PE150, insert 220 +/- 30 bp, 10x major plus 4x alternate, error rate 0.002,
three biological contexts, two-strain/no-target samples, and three technical
seeds. Exact recovery is evaluated only in the complete-observability subset;
all simulated positive cells form a separate natural-sampling endpoint.

The paired-witness co-primary endpoint uses the unchanged V21f6i caller on a
360 bp path, PE150, 10x + 4x, and gapped-narrow inserts 420 +/- 15 bp. Correct
and frozen R2-rotation broken links use identical read multisets. Pairing is
tested with an exact one-sided sign-flip test on the six genome-level mean
paired differences.

The following controls are frozen:

- tandem-repeat and donor-segment contexts represent cyclic-repeat and HGT
  boundaries;
- gapped-wide 420 +/- 60 bp libraries test fragment-gap robustness;
- major-only no-target cells test alternate false positives;
- 25% heterogeneous chimeric fragments test chimera rejection;
- an equal-distance synthetic sibling substitution tests nearest-outside target
  specificity;
- MEGAHIT 1.2.9 runs on the identical short-cell FASTQ for one frozen seed and
  reports truth-containing contigs and no-target target containment. It is a
  descriptive mature-assembler comparator; only successful execution is gated.

Caller input excludes truth, sample label, source label, observability,
fragment origin, reference candidates, and permutation nulls. The paired
witness caller does not materialize maximal matching extensions and never sums
weights across alternative witnesses.

## Promotion gates

All gates are conjunctive:

- complete-observability genome-macro exact recovery at least 0.80;
- every genome has non-zero complete exact recovery;
- context floors: substitution 0.80, tandem repeat 0.30, donor segment 0.80;
- short no-target false alternate and nearest-outside false-target rates at
  most 0.02;
- gapped-narrow long recovery at least 0.10 and correct-minus-broken gain at
  least 0.05;
- exact genome-clustered one-sided pairing p-value at most 0.05 and no negative
  biological-context delta;
- gapped-wide correct-minus-broken delta is non-negative;
- long no-target and chimera H1 rates at most 0.02;
- zero wrong exact calls, resource abstentions, rank pruning, reference
  candidates, and source-reuse violations;
- deterministic replay, maximum caller-cell runtime 10 seconds, RSS below 2
  GiB, and all frozen MEGAHIT jobs complete.

Pass closes #24 and unblocks V22 / #11. Fail publishes the boundary and leaves
V22 blocked.
