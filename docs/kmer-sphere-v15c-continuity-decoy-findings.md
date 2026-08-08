# K-mer sphere V15c continuity-decoy findings

## Executive conclusion

V15c passed every frozen mechanism gate.  With branch evidence fixed at six or
seven distributed anchors, matched branch relaxation called all 120 synthetic
libraries.  The flank composite rejected all 96 continuity-broken libraries and
retained all 24 balanced-linked controls.  Every one of the 24 independently
seeded, paired anchor-set blocks showed the complete expected separation; neither
caller produced an absent-label call.

The strongest comparison preserved both branch and balanced left/right flank
sequences and changed only whether they occupied the same read pair.  The
branch-only rule called 24/24 linked and 24/24 unlinked libraries.  The flank
composite called 24/24 linked libraries and 0/24 unlinked libraries.  This closes
the V15b implementation/logic question: the feature genuinely responds to
pair-level continuity, not merely aggregate flank density.

This remains a controlled synthetic mechanism proof.  It does not establish how
often such topology decoys occur in natural or empirical data, nor that flank
continuity improves real-sample specificity.  The production eight-anchor caller
and the stable 0.5x operating point therefore remain unchanged.

![V15c summary](../results/kmer_sphere_v15c_continuity_decoy_summary.png)

## Frozen paired design

The [preregistration](kmer-sphere-v15c-continuity-decoy-preregistration.md)
and machine contract were frozen before sequence generation.  V15c used four
leakage-free folds from the V15b heldout partition:

- HDE04 Indica and Ncuspy 516;
- HDE06 Y7XP and 1A8_2.

Each fold crossed branch bandwidth six and seven with three independently seeded
anchor sets.  These 24 anchor-set blocks are the experimental units.  Within each
block, the identical anchors and identical balanced left/right allocation were
subjected to five paired topology transformations.  The resulting 120 libraries
are repeated transformations, not 120 independent biological replicates.

Every library contained exactly three times its bandwidth in PE150 pairs.  This
held total pair count constant within bandwidth and prevented library size from
being confounded with topology.  The 120 libraries contained 2,340 pairs in total
and were scanned in a stable-hash randomized order.

## Topology interventions

| Topology | Branch arrangement | Flank arrangement | Intended test |
|---|---|---|---|
| Anchor-only broken | Anchor + random mate | Absent | Is any flank required? |
| Left-only broken | Anchor + left flank | All left | Is side balance required? |
| Right-only broken | Anchor + right flank | All right | Is side balance required? |
| Balanced-unlinked broken | Anchor and balanced flank in separate pairs | Present globally, unlinked | Is same-pair linkage required? |
| Balanced-linked control | Anchor + balanced left/right flank | Same pair | Positive mechanism control |

For the balanced linked/unlinked comparison, branch-anchor and flank sequence
copies were the same.  The unlinked condition placed them in separate pairs and
used filler pairs to preserve total pair count; the linked condition placed them
as mates in the same pair.  This is the cleanest causal manipulation in V15c.

The original branch definition remained at least two branch-marker islands in
one pair/anchor.  A flank link required a branch and side-specific flank marker
in the same pair and anchor.  No V15b threshold or marker was changed.

## Exact topology audit

All 120 libraries exactly matched their frozen construction:

- occupied branch anchors equaled six or seven as requested;
- total branch-phased pairs equaled the same bandwidth;
- maximum single-anchor concentration equaled `1 / bandwidth`;
- each library contained exactly `3 × bandwidth` pairs;
- observed left/right/union counts exactly matched the topology; and
- the opposite label remained absent from all rule outputs.

| Topology | Libraries | Median left links | Median right links |
|---|---:|---:|---:|
| Anchor-only broken | 24 | 0.0 | 0.0 |
| Left-only broken | 24 | 6.5 | 0.0 |
| Right-only broken | 24 | 0.0 | 6.5 |
| Balanced-unlinked broken | 24 | 0.0 | 0.0 |
| Balanced-linked control | 24 | 3.5 | 3.0 |

The balanced-unlinked result is important: the library contains flank sequences,
but linked-anchor counts remain zero because those sequences are not paired with
their branch anchor.  This independently verifies that the scanner does not
collapse library-wide density into false continuity.

## Frozen caller comparison

| Topology | Production o8/t8 | Matched branch o6/t6 | Flank composite |
|---|---:|---:|---:|
| Anchor-only broken | 0/24 | 24/24 | 0/24 |
| Left-only broken | 0/24 | 24/24 | 0/24 |
| Right-only broken | 0/24 | 24/24 | 0/24 |
| Balanced-unlinked broken | 0/24 | 24/24 | 0/24 |
| Balanced-linked control | 0/24 | 24/24 | 24/24 |

The production baseline abstained by design because it requires eight occupied
anchors.  The matched branch rule called all libraries because it sees the same
six/seven distributed branch observations regardless of pair topology.  The
flank rule rejected anchor-only, one-sided and balanced-but-unlinked constructs,
while retaining balanced same-pair traversal.

Across HDE04/HDE06 and bandwidth six/seven, all four strata achieved 6/6 fully
discriminated anchor-set blocks.  This replication shows the mechanism is not
specific to one fold, label, bandwidth or anchor sample.

## Frozen gates

| Gate | Result | Threshold | Status |
|---|---:|---:|---|
| Libraries completed | 120/120 | 120 | pass |
| Exact topology violations | 0 | 0 | pass |
| Production baseline calls | 0/120 | 0 | pass |
| Branch-relaxed target misses | 0/120 | 0 | pass |
| Broken-topology flank calls | 0/96 | 0 | pass |
| Linked-control flank misses | 0/24 | 0 | pass |
| Absent-label calls across all rules | 0 | 0 | pass |
| Fully discriminated paired blocks | 24/24 | 24 | pass |
| Peak RSS | 0.419 GB | below 16 GB | pass |

`mechanism_demonstrated=true` and `promote_caller=false` are intentionally both
recorded in the result.

## What V15c resolves

V15b found that branch-only o6/t6 and the flank composite had identical 0.25x
performance on real-genome FASTQs.  It could not tell whether flank conditions
were redundant or whether the panel simply lacked a continuity-breaking challenge.

V15c shows the latter is at least logically possible.  Under controlled constructs:

- branch bandwidth alone cannot distinguish linked from unlinked evidence;
- aggregate flank presence alone is insufficient;
- one-sided density is insufficient; and
- same-pair linkage plus two-sided library coverage provides the intended filter.

This validates the k-mer-sphere intuition that a local branch is better described
by traversed neighboring structure than by isolated points alone.

## What V15c does not resolve

The controls are deliberately assembled from exact source anchor and flank
sequences, without sequencing error, insert-size dispersion, GC bias or complete
genome context.  They are software/mechanism controls, not organisms.  Moreover,
the branch-bearing fragments are genuine identity-bearing sequences; calling them
a biological false positive would be inappropriate.  They are “decoys” only with
respect to the stricter continuity claim.

The next evidence needed is a biological or empirical challenge containing
distributed branch-like hits whose pair topology is naturally discordant.  Good
candidates are recombinant/outside genomes, contamination or library-chimera
constructs, and empirical discordant-pair pools.  A future test should keep the
same matched branch/flank rules frozen and require a real specificity gain without
losing 0.25x heldout sensitivity.  Until then, V15c supports keeping flank features
as an experimental discriminator, not replacing the production caller.

## Reproducible artifacts

- Preregistration: `docs/kmer-sphere-v15c-continuity-decoy-preregistration.md`
- Frozen contract: `results/kmer_sphere_v15c_continuity_decoy_contract.json`
- Complete validation: `results/kmer_sphere_v15c_continuity_decoy_validation.json`
- Summary figure: `results/kmer_sphere_v15c_continuity_decoy_summary.png`
- Code: `kmer_sphere_v15c_continuity_decoy.py`
- Tests: `test_kmer_sphere_v15c_continuity_decoy.py`
