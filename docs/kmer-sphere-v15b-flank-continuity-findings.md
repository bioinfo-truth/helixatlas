# K-mer sphere V15b flank-continuity findings

## Executive conclusion

V15b's frozen composite-rule gates all passed.  On the heldout half of the
materialized V15a panel, the locked flank-aware rule increased correct 0.25x
target calls from 11/16 to 14/16, preserved 16/16 calls at 0.5x, produced no
target calls in 16 zero-depth libraries, and produced no calls of either label
in four strict-negative libraries.  All 68 heldout branch-count vectors exactly
matched V15a; the same was true for all 68 development libraries.

The decisive scientific conclusion is more conservative than the gate result.
A post-selection matched-threshold ablation showed that branch-only relaxation
from eight to six occupied/phased anchors also scored 14/16 at heldout 0.25x.
The flank conditions did not veto any 0.25x rescue.  They vetoed one asymmetric
branch-relaxed HDE06 call at 0.1x, but that library was a true positive.  Thus
V15b demonstrates that the composite rule can recover sparse real signals
without observed specificity loss in this small panel; it does **not** show
that flank continuity, rather than the lower branch threshold, caused the
0.25x gain.  The production caller and stable 0.5x operating point should not
yet change.

![V15b summary](../results/kmer_sphere_v15b_flank_summary.png)

## Frozen design

The [preregistration](kmer-sphere-v15b-flank-continuity-preregistration.md),
136-library split, feature definition, 36-rule candidate grid and heldout gates
were frozen before any V15b flank outcome was scanned.  V15a's eight positive
genomes were stratified by label and known difficulty:

| Partition | HDE04 genomes | HDE06 genomes | Strict negatives |
|---|---|---|---|
| Development | F3-48, BgG5_1 | MSK.21.44, Y7FG | 2 genomes |
| Heldout | Indica, Ncuspy 516 | Y7XP, 1A8_2 | 2 genomes |

Each positive genome contributed two contexts, four depths and two FASTQ seeds
(16 libraries); each strict negative contributed two 10x libraries.  This gave
68 libraries per partition.  The genome is the biological unit.  Contexts and
FASTQ seeds are repeated/technical measurements, not independent genomes.

The baseline branch outcomes and genome difficulty were already public in
V15a.  Consequently V15b is a heldout test of the newly added feature, not a
new independent biological validation cohort.

## Training-only flank construction

For each fold, the test genome remained excluded from marker construction.
The immediate 150 bp to the left and right of each callable 150 bp V14 branch
anchor supplied canonical 31-mer candidates.  A flank marker had to be:

- single-copy in the anchor-source genome;
- present in at least 80% of the remaining core-quality neighborhood members;
- supported by at least three submitter cohorts;
- absent from the immutable branch-marker set; and
- uniquely assigned to one label/anchor/side within the fold.

Unlike identity-bearing branch markers, flanks were not required to be absent
outside the neighborhood.  They can measure traversal opportunity but cannot
call by themselves.  Anchors required at least five retained markers on each
side.

The unified candidate scan tested 59,305 source-flank k-mers across all 292 V7
assemblies.  Across the 12 used folds, each label retained 58--117 double-sided
flank-callable anchors; every retained side met the five-marker minimum.  HDE06
positive folds used only four training members after excluding their test
genome, so these prevalence estimates remain intrinsically small-panel.

## Pair linkage and locked rule

The original branch count was unchanged: one read pair contributes once to an
anchor only when it contains markers from at least two branch islands.  A flank
link requires the same pair and anchor to contain any branch marker plus a
side-specific flank marker.  Per library/label, V15b measured:

- occupied and total branch-phased anchors/pairs;
- maximum single-anchor concentration;
- left-linked, right-linked, union-linked and bidirectionally linked anchors;
- left/right linked-pair totals and side balance.

The baseline `sparse_o8_t8_c050` call always remained valid.  Rescue could occur
only after baseline abstention.  Development selected
`flank_o6_t6_s2_u4`: at least six occupied anchors, six branch-phased pairs,
maximum concentration 0.50, two left-linked anchors, two right-linked anchors,
and four anchors in their union.

All 36 candidates satisfied development safety constraints.  The selected rule
won the preregistered accuracy/strictness ordering: development 0.25x target
calls increased from 12/16 to 15/16, with no 0x target call, no strict-negative
call and no lost 0.5x baseline call.  The selection JSON and full development
artifact were checksum-locked before heldout scanning.

## Heldout result

| Heldout label/context | Baseline 0.25x | Composite 0.25x | Composite 0.5x |
|---|---:|---:|---:|
| HDE04 + outside background | 3/4 | 4/4 | 4/4 |
| HDE04 + 10x HDE06 | 3/4 | 3/4 | 4/4 |
| HDE06 + outside background | 2/4 | 3/4 | 4/4 |
| HDE06 + 10x HDE04 | 3/4 | 4/4 | 4/4 |
| **Total** | **11/16** | **14/16** | **16/16** |

Three heldout 0.25x seeds were rescued:

| Genome/context | Branch occupied / total | Left / right / union links |
|---|---:|---:|
| Indica, outside background | 7 / 7 | 12 / 16 / 25 |
| Y7XP, 10x HDE04 | 6 / 6 | 6 / 9 / 12 |
| 1A8_2, outside background | 7 / 7 | 13 / 12 / 18 |

The two remaining misses were Ncuspy in one challenged seed (3 occupied, 3
total) and 1A8_2 in one clean seed (4 occupied, 5 total).  Both fail the branch
floor before flank evidence is considered.  At the stricter genome/context
level requiring both seeds, 0.25x improved from 4/8 to 6/8 cells.  It is still
not uniformly reliable; 0.5x remained 8/8 cells and 16/16 seeds.

The composite also called 2/16 true target seeds at 0.1x in development and
2/16 in heldout.  These are sensitivity observations, not evidence for a stable
0.1x operating point.

## Matched ablation: what caused the gain?

The preregistered gates compared the composite with the eight-anchor baseline,
but they did not include a branch-only rule using the newly selected six-anchor
threshold.  After selection, that exact matched control was therefore computed
and explicitly labeled descriptive.

| Partition/depth | Baseline o8/t8 | Branch-only o6/t6 | Flank composite |
|---|---:|---:|---:|
| Development 0.1x | 0/16 | 2/16 | 2/16 |
| Development 0.25x | 12/16 | 15/16 | 15/16 |
| Heldout 0.1x | 0/16 | 3/16 | 2/16 |
| Heldout 0.25x | 11/16 | 14/16 | 14/16 |

At the target 0.25x endpoint, the branch-only and flank-composite outcomes were
identical in both partitions.  The only flank-specific veto in all heldout
baseline-abstaining label opportunities occurred at 0.1x for one clean 1A8_2
seed: six branch anchors and six pairs passed the relaxed branch rule, but its
links were strongly asymmetric (one left versus seven right), below the
two-per-side threshold.  Because the sample truly contained HDE06, this veto
reduced sensitivity; no false-positive challenge required it.

This means the current data establish correlation between sparse branch
evidence and abundant local flank links, but not incremental discrimination by
the flank.  The panel lacks a sufficient class of decoys that preserve six
distributed branch hits while breaking genuine before/after continuity.

## Frozen gates and implementation audit

| Gate | Heldout result | Threshold | Status |
|---|---:|---:|---|
| Marker construction/leakage violations | 0 | 0 | pass |
| Heldout libraries completed | 68/68 | 68 | pass |
| Libraries with branch-count mismatch | 0/68 | 0 | pass |
| Baseline-call mismatches versus V15a | 0/68 | 0 | pass |
| True-target calls at 0x | 0/16 | 0 | pass |
| Calls in strict-negative libraries | 0/4 | 0 | pass |
| Target misses at 0.5x | 0/16 | 0 | pass |
| Added correct 0.25x calls | +3 | at least +1 | pass |
| Peak RSS | 0.479 GB | below 16 GB | pass |

Across development and heldout together, all 136 branch-count vectors and all
baseline calls exactly reproduced V15a while rescanning 17,722,042 paired
reads.  The marker build peaked at 0.973 GB; development and heldout scans
peaked at 0.501 and 0.479 GB, respectively.

`all_pass=true` correctly records success of the preregistered composite-rule
test.  It must not be interpreted as proof that flank evidence adds value over
an equally relaxed branch rule.

## Decision and next experiment

Keep `sparse_o8_t8_c050` as the locked caller and 0.5x as the stable operating
point.  V15b does not justify promoting a six-anchor rule or claiming a lower
limit of detection.

The next decisive experiment should make the matched branch-only arm primary
and include continuity-breaking negative controls:

1. generate distributed six-to-seven-anchor decoys with the same branch count
   and concentration as real 0.25x samples, but shuffle or transplant flanks so
   left/right pair linkage is broken;
2. include recombinant/outside genomes containing isolated branch-like loci,
   plus the existing true genomes at 0.1x, 0.25x and 0.5x;
3. freeze branch-only and flank-composite rules before opening outcomes; and
4. require flank evidence to reduce decoy false calls relative to branch-only
   relaxation while preserving heldout 0.25x sensitivity.

Larger biological panels and empirical insert-size/error distributions are
also required before any operating-point change.  If flank adds no specificity
under that targeted challenge, its extra complexity should be rejected.

## Reproducible artifacts

- Preregistration: `docs/kmer-sphere-v15b-flank-continuity-preregistration.md`
- Frozen contract: `results/kmer_sphere_v15b_flank_contract.json`
- Training-only markers: `results/kmer_sphere_v15b_flank_markers.json.gz`
- Development: `results/kmer_sphere_v15b_development.json`
- Locked selection: `results/kmer_sphere_v15b_selection.json`
- Heldout result and ablation: `results/kmer_sphere_v15b_heldout.json`
- Summary figure: `results/kmer_sphere_v15b_flank_summary.png`
- Code: `kmer_sphere_v15b_flank_continuity.py`
- Tests: `test_kmer_sphere_v15b_flank_continuity.py`
