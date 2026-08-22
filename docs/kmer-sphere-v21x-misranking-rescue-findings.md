# V21x phase rescue of a misranked path combination: findings

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/124>

## Decision

All 20 frozen gates passed. Bounded paired-fragment phase can rescue a true
joint sphere-path combination that marginal single-event evidence ranks second,
and it does so at the preregistered additive evidence boundary. The V21v merger
is retained. This remains a controlled development result, not production
qualification.

## Main result

The randomized replay contained 96 matched factorial blocks and 288 arms. In
all 96 blocks, phased and unlinked arms had exactly the same oriented read and
quality multiset. Without shared pair identity, the wrong combination—true
first event plus the higher-depth decoy allele at the second event—ranked first,
and the complete truth ranked second.

Paired phase changed that result exactly as frozen:

| True spanning molecules | Excess decoy reads | Unlinked truth rank | Phased truth rank | Phased truth margin |
|---:|---:|---:|---:|---:|
| 4 | 1 | 2 | 1 | +0.7042 |
| 4 | 2 | 2 | 2 | -2.5917 |
| 8 | 1 | 2 | 1 | +4.7042 |
| 8 | 2 | 2 | 1 | +1.4083 |

Across sources, technical repeats, separations, and insert dispersions, 72/96
blocks were rescued and the prespecified 24 blocks with four molecules against
a two-read deficit deliberately remained unresolved in favor of the decoy. The
truth margin was exactly `P - E*log(27)` in every block, with zero numerical
deviation. Relative to the unlinked arm, phase added exactly P units.

This is important because the merger neither guarantees that paired evidence
wins nor applies a presence threshold. It combines independent plugin opinions:
four bounded phase votes overturn one Q10 marginal read but correctly do not
overturn two; eight votes overturn both. The output remains the best-supported
local equivalence-class hypothesis under the combined evidence.

## Safety and computational findings

- Both truth events and the distinct second-event decoy were extracted in all
  positive arms; no truth candidate was created by the phase plugin.
- The phased arms published exactly 4/8 informative molecule opinions;
  unlinked arms published zero.
- Per-molecule phase mass was exactly bounded at one, relations were evaluated
  once, the path carrier was unchanged, and no upstream evidence was rescored.
- All 96 matched-major-only arms produced zero alternate events.
- All three independent equal-conflict controls retained exactly two tied best
  explanations.
- The largest local complete space was six combinations, maximum queue size was
  four, maximum arm time was 0.0056 seconds, and peak RSS was 0.280 GiB.

## Roadmap meaning

V21w showed that real spanning pairs add calibrated combination margin. V21x
now shows the stronger behavior the caller needs: those local phase opinions can
change the selected top hypothesis when their combined evidence is sufficient,
while weak evidence does not force a call. This validates the merger's core
joint-inference semantics in a unique-coordinate setting.

The next boundary is representation robustness rather than more additive-score
examples: introduce repeated/multi-coordinate endpoint lifts and verify that one
physical molecule still contributes at most one total vote across its placement
equivalence class. The expected output may remain multiple explanations when
the sphere path is genuinely non-identifiable; success is calibrated quotient
inference, not forced unique strain resolution.
