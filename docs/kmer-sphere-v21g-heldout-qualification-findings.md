# V21g genome-disjoint heldout qualification findings

Issue: [#24](https://github.com/bioinfo-truth/helixatlas/issues/24)

## Decision

V21g is a completed, informative failed qualification. Nineteen of 21 frozen
gates passed. The result therefore retains V19 as the production baseline and
keeps V22 blocked. No threshold repair was performed after the six reserved
genomes were opened.

![V21g heldout summary](../figures/kmer_sphere_v21g_heldout_summary.png)

## Main results

| Endpoint | Heldout result | Frozen gate | Outcome |
|---|---:|---:|---|
| Complete-observability genome-macro exact | 86.3% (50 cells) | >=80% | Pass |
| Minimum per-genome complete exact | 77.8% | >0% | Pass |
| Natural-sampling genome-macro exact | 79.6% (54 cells) | Descriptive | — |
| Short no-target false alternate | 0/54 | <=2% | Pass |
| Nearest-outside false target | 0/6 | <=2% | Pass |
| Narrow correct truth-containing H1 | 50.0% | >=10% | Pass |
| Narrow broken truth-containing H1 | 16.7% | — | — |
| Narrow correct-minus-broken | +33.3 pp | >=+5 pp | Pass |
| Genome-clustered exact sign-flip test | p=0.03125 | <=0.05 | Pass |
| Wide correct-minus-broken | -11.1 pp | >=0 pp | **Fail** |
| Long no-target H1 | 0 | <=2% | Pass |
| Chimera H1 | 0/18 | <=2% | Pass |
| Resource abstentions | 5/162 long/control arms | 0 | **Fail** |
| Maximum caller-cell runtime | 6.19 s | <=10 s | Pass |
| Peak RSS | 0.333 GiB | <2 GiB | Pass |

The short exact endpoint generalized across all six genomes. Per-genome
complete-observability exact recovery ranged from 77.8% to 100%. Substitution
and donor-segment contexts each reached 94.4%; tandem repeat reached 69.4%,
lower but above its frozen 30% floor. The 6.7-point gap between complete (86.3%)
and natural sampling (79.6%) remains evidence that missing local edges, not only
inference quality, limits end-to-end recovery.

The narrow-insert paired result is a strong confirmation of the sphere-path
mechanism. Correct links improved recovery in five genomes and tied in one; the
genome-level mean gain was +33.3 points, with an exact one-sided clustered
sign-flip p-value of 0.03125. Every biological context was positive: donor
segment +16.7, substitution +16.7, and tandem repeat +66.7 points. The result
supports paired reads as genuine path constraints rather than duplicated read
votes.

Safety behavior was clean. Short no-target, long no-target, nearest-outside
target confusion, and heterogeneous chimera H1 were all zero. There were no
wrong exact sequences, reference candidates, source reuse, or rank pruning.
Deterministic replay passed.

MEGAHIT 1.2.9 completed all 36 identical-FASTQ comparison cells. It contained
the alternate 100 bp truth in 61.1% of positive cells and produced zero target
containment in no-target cells. HelixAtlas reached 86.3% exact in its complete
subset and 79.6% under natural sampling. These numbers are descriptive rather
than a formal superiority claim: the assembler endpoint is truth containment,
not an anchor-bounded exact caller, and uses one technical seed.

## Why qualification failed

Both failed gates localize to the broad insert distribution, not to the
calibrated narrow-insert regime.

Five explicit resource abstentions occurred only in gapped-wide positive cells:

- three arms exceeded the 20,000 retained-state bound after wide insert
  uncertainty expanded factor start ranges;
- two arms in one tandem-repeat cell produced 15 seed offsets, exceeding the
  frozen per-read-pair offset bound.

The wide correct-minus-broken recovery was 27.8% versus 38.9%. This is not
explained only by abstention. Some broken pairs accidentally created
source-disjoint overlapping factors whose very broad placement intervals still
accepted the truth. In one donor cell, the correct arm explicitly abstained
while the broken arm formed 17 admissible minimum witnesses. A minimum
two-factor witness is therefore sufficient under a calibrated narrow fragment
distribution, but too permissive when insert uncertainty makes many offsets
nearly equivalent.

The appropriate interpretation is not “paired reads do not help.” They helped
strongly and significantly in the calibrated geometry. The remaining defect is
that fragment-length likelihood is currently used to generate broad placement
ranges but is not retained strongly enough inside the witness equivalence to
penalize diffuse or broken geometries.

## Operational erratum

The first execution completed every frozen cell and then stopped during summary
construction because the runner referenced a nonexistent gate-key alias. No
summary outcome was inspected. The exact one-line aggregation-key correction,
original hashes, and exception location are recorded in
`results/kmer_sphere_v21g_heldout_operational_erratum.json`. The corrected run
used identical data, seeds, caller, thresholds, and gate formulas. This was an
operational repair, not threshold repair.

## Roadmap consequence

The reserved V21g panel is consumed and must never be reused for promotion.
The next development step should be V21h: represent fragment insert likelihood
inside the paired-witness factor, collapse offset-equivalent states before
materialization, and prove that broken/wide pairs cannot gain support merely by
spanning a broad interval. Development should target the two observed overflow
classes without relaxing the frozen safety bounds. Only after that passes may a
new genome-disjoint panel be frozen for a separate requalification; V22 remains
blocked until then.
