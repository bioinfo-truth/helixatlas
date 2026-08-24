# V21z insert-faithful geometry diagnostic findings

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/126>

## Status and decision

This is a transparent post-outcome diagnostic of the immutable V21z negative
result, not a replacement run, qualification, or gate repair. The original
result and its four failed frozen gates remain published unchanged.

The diagnostic corrects one runner implementation defect only: the original
natural-locus read starts made realized insert sizes depend on repeat length
(`L+90` for the near molecule and `L+80` for the far molecule) instead of
realizing the frozen 210 bp insert. Panel, loci, gates, pipeline, k, Top-K,
phase weight, arms, read count, and jitter layouts are unchanged.

With every near/far molecule realizing exactly 210 bp, the core informative
phase mechanism converges on all six loci and both jitters (12/12 rows): truth
rank 1, unique best, positive margin, no evaluation errors. The diagnostic
remains a formal frozen-gate failure only because two secondary V21y
fixture-derived contracts do not transfer: placement assignments <=4 and
unique-coordinate total margin gain exactly +1. The decision is
`retain_core_phase_mechanism_and_rederive_secondary_natural_repeat_contract`.

## Geometry defect in the original runner

The original runner placed the near R2 at `100 + L + 10` and the far R2 at the
copy-2 end, while keeping the configured insert mean at 210 +/- 10 bp. This
made realized inserts `L+90` / `L+80`. Informative margins showed a dose-response
with the resulting mismatch:

| Accession | Repeat L | Maximum |insert-210| | Original informative outcome |
| --- | ---: | ---: | --- |
| GCF_049674955.1 | 121 | 9 bp | margin 2.62 |
| GCF_028021195.1 | 131 | 11 bp | margin 2.43 at jitter 5 |
| GCF_023983615.1 | 134 | 14 bp | margin 2.10 |
| GCF_003330865.1 | 172 | 52 bp | margin 2.6e-5 |
| GCF_050209195.1 | 166 | 46 bp | truth assignment failure |
| GCF_026250525.1 | 202 | 82 bp | three-way tie, margin 0.0 |

The corrected layout places each R1 110 bp before its R2: the near pair ends
copy-1 R1 ten bases before the copy end and starts R2 at the spacer boundary;
the far pair mirrors this at copy 2 and the downstream margin. With PE100 both
pairs realize insert 210 and fit every frozen path interval.

## Gate changes

Exactly two original failures recover:

- `all_requested_events_observable`: false -> true. Psychrobacillus and
  Cutibacterium no longer generate the runner-layout-specific extra event
  decomposition; every evaluation completes and all requested events have a
  unique truth assignment.
- `informative_opposite_geometry_converges`: false -> true. All 12 informative
  rows become truth rank 1 with a single best hypothesis. Ten rows have margin
  `log(20)=2.995732`; Psychrobacillus has positive margin `log(4)=1.386194`.

This retires the original attribution of a general natural-sequence
observability failure and the Chondrinema phase-convergence failure. Both were
specific to the length-dependent insert/read-window implementation.

## Failures that survive

### Placement count gate

Streptomyces still requires 9 read-placement network assignments, above the
frozen V21y fixture bound of 4. This is a real transfer failure of that exact
count bound, but not a practical resource alarm: local hypothesis space is 16,
queue 11, maximum arm time 0.0036 s, and RSS 0.36 GiB. The natural-repeat
contract should re-derive placement bounds instead of treating the synthetic
fixture's exact value as universal.

### Unique-coordinate gain gate

The requirement that paired-minus-unlinked *total truth margin* increase by
exactly +1 is not invariant on natural carriers even though phase mass stays
bounded at one unit:

- Psychrobacillus: one two-term factor exists but both truth and competitor
  satisfy it, so the margin gain is 0 on both jitters.
- Chondrinema: jitter 5 gains exactly +1; jitter 0 gains 2.9917 because paired
  insert geometry contributes differential margin in addition to the one-unit
  phase factor.
- all other loci/jitters gain exactly +1.

No molecule contributes more than one phase unit and no factor is evaluated
more than once. The failed gate conflates phase-factor mass with total joint
margin after legitimate upstream pairing/geometry opinions. A future contract
should test factor contribution and evidence ownership separately rather than
require the total margin difference to equal the factor weight.

## Revised roadmap meaning

The core V21y max/OR molecule-level phase mechanism is supported on this
natural-repeat development panel after correcting the runner geometry:
12/12 informative rows uniquely recover truth with bounded phase mass and
exact V21w/V21x/V21y regressions.

This is not a formal V21z pass because the correction is outcome-informed and
two frozen gates still fail. The next preregistered design should:

1. preserve insert-faithful materialization as an explicit frozen fixture
   invariant;
2. replace the universal placement-count=4 gate with a natural-carrier local
   complexity envelope while keeping hard runtime/RSS/queue limits;
3. separate phase-factor contribution (`<=1`, evaluated once) from total joint
   margin, which may legitimately include insert geometry;
4. use fresh genomes for any qualification claim; the revealed V21z panel is
   development material.

V19 remains the released production baseline.
