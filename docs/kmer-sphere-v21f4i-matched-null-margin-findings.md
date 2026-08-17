# V21f4i findings: fixed-pair matched-null edge margin

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4i **fails every frozen matched-null separation gate**. Using exactly the
same truth/competitor paths and positive-derived flanks makes the scores comparable
within each block, but none of the three positive normalized margins exceeds its
matched no-target envelope. The global null envelope is 1.00 versus a minimum
positive margin of 0.055. A same-case edge ranker is not authorized, no samples
are added, and heldout remains sealed.

This result does not erase V21f4h's identity finding. It establishes a sharper
boundary: pairwise directed-edge margin can choose between two candidates, but
cannot by itself prove that the alternate strain exists.

## Frozen result

| Gate | Result | Required | Pass |
|---|---:|---:|:---:|
| Positive margins | 3/3 positive | 3/3 | yes |
| Positive exceeds matched null | 0/3 | 3/3 | **no** |
| Global complete separation | 0.055 min positive vs 1.000 max null | positive > null | **no** |
| Global null envelope | 1.000 | <=0.05 | **no** |
| Correct positive > broken | 2/3 | >=1/3 | yes |
| V21f4h reproduction | 3/3 | exact | yes |
| Candidate fairness / deterministic | yes / yes | required | yes |
| Peak RSS | 0.320 GiB | <2 GiB | yes |

Matched normalized margins were:

| Context / geometry | Positive correct | Positive broken | No-target correct | No-target broken | Null envelope |
|---|---:|---:|---:|---:|---:|
| substitution / abutting | **+0.581** | +0.564 | **+1.000** | +1.000 | 1.000 |
| tandem repeat / gapped narrow | **+0.063** | +0.097 | **-0.194** | -0.194 | 0.194 |
| donor segment / gapped wide | **+0.055** | +0.053 | **-0.198** | -0.181 | 0.198 |

The substitution no-target gives truth-like path score 44.70 and competitor score
zero, producing a perfect normalized margin even though the alternate strain is
absent. Tandem no-target instead favors the competitor (75.63 versus 111.93), and
donor no-target does the same (128.00 versus 191.21). Null does not necessarily
produce a tie; it can strongly prefer whichever candidate better represents major
background structure.

## Attribution: pairwise-exclusive is not alternate-exclusive

The frozen edge definition was exclusive only between truth and its competitor.
It did not require the edge to be absent from the major path/background. A
read-only attribution gives:

| Context | Truth-exclusive edges | Also in major | Observed in no-target | Observed and in major |
|---|---:|---:|---:|---:|
| substitution | 21 | **21** | 21 | **21** |
| tandem repeat | 69 | **61** | 21 | **21** |
| donor segment | 112 | **42** | 42 | **42** |

For substitution, every edge that distinguished truth from the wrong candidate is
ordinary major-path evidence. No-target therefore prefers truth more strongly than
positive. Donor contains major-derived evidence on both sides: all 42 no-target-
observed truth-exclusive edges and all 70 observed competitor-exclusive edges also
occur in the single inferred major path.

Tandem repeat exposes an additional issue. The competitor has 65 exclusive edges
observed in no-target even though none occur in candidate zero. Candidate zero is
not a complete major-background model in a repeat locus; a major basin or empirical
null is required.

## Interpretation

There are two distinct questions:

1. **Presence:** is there evidence absent from the major/background model that
   requires an alternate strain?
2. **Identity:** conditional on alternate presence, which alternate path best fits
   those reads?

V21f4h provides promising evidence for question 2. V21f4i shows that its statistic
does not answer question 1. A candidate can beat another candidate in no-target
because it is a better representation of the major strain, not because the target
alternate exists.

## Decision

Reject pairwise-exclusive margin as a standalone presence or reporting statistic.
Do not tune its threshold and do not implement the ranker yet. Retain exact directed
edges for conditional identity ranking only.

The next experiment must be major-conditioned and remain on these cases. Build a
background as a major-path basin plus empirical no-target edge support. Presence
evidence must be exclusive to both the major background and the nearest alternate
competitor, or be expressed as positive excess over a calibrated background model.
Only after a separate presence gate passes may the V21f4h identity margin select
among alternate paths. Broader development and heldout remain closed.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4i-matched-null-margin-preregistration.md`
- contract: `results/kmer_sphere_v21f4i_matched_null_margin_contract.json`
- matched rows: `results/kmer_sphere_v21f4i_matched_null_margin.json`
