# Unitig–Bubble v2 preregistration

Status: frozen before inspecting any v2 development or held-out detection
result.

## Biological claim

A minor strain is supported only when multiple independent fragments form a
local alternative sequence path that diverges from, and rejoins, a dominant
band. Conserved reads need not be assigned to a strain. Reads without enough
overlap, anchoring, or path support must remain unclassified.

The v2 analysis therefore does not require a globally connected read cloud.
Global within-strain fragmentation is explicitly removed from the advancement
gate.

## Fresh window panel

The HDE06–HDE04 isolate pair is retained, but every 10 kb region used by
Flow–Band/linkage-diffusion v1 is excluded in either genome. An exhaustive
scan found only three non-overlapping conserved regions after exclusion, so
before any detector result was inspected the feasible allocation was frozen
as:

- one conserved plus four low-, four medium-, and four high-divergence 2 kb
  windows for development;
- the same allocation for held-out evaluation; and
- no overlap within the new panel or with the old panel in either genome.

Selection uses sequence divergence only to balance strata. It does not inspect
detector output. Development and held-out libraries use 20× total coverage,
minor coverage 0× or 5×, substitution-error rates 0.002 or 0.01, and three
independent simulation replicates. The independent unit for uncertainty
estimation is a simulated library; windows are nested observations.

The implementation smoke test used seed 20260801. Its development windows are
retained, but every smoke-test held-out region is discarded after the smoke
run. The final held-out panel uses seed 20260802 and excludes both the complete
v1 panel and every smoke-test region. Thus no formal held-out detection result
is observed before configuration and code freeze.

## Four evidence conditions

1. **No template** — a read-overlap graph may identify a supported alternate
   component, but has no assumed ordering. Missing left/right rejoin evidence
   forces abstention.
2. **Self unitig** — a pruned read de Bruijn graph supplies a dominant,
   coverage-weighted unitig band. Alternative paths must diverge from and
   rejoin that band.
3. **External reference** — the HDE06 window is supplied as the dominant
   template. HDE04 sequence and strain labels remain hidden. This isolates
   read-to-template anchoring from de novo backbone construction.
4. **Coordinate oracle** — simulator provenance, true read starts, and both
   error-free source sequences provide perfect branch placement and complete
   the truth de Bruijn paths. Its evidence channels include everything
   available to self-unitig plus the privileged truth graph. This is the only
   condition allowed to read source labels and is an observability upper
   bound, not a deployable method or a source of deployable parameters.

The diagnostic gaps are defined on held-out medium/high branch recall:

- signal gap = 1 − coordinate-oracle recall;
- anchoring gap = coordinate-oracle − external-reference recall;
- assembly gap = external-reference − self-unitig recall; and
- topology gap = self-unitig − no-template recall.

Negative gaps are reported as observed and are not truncated.

## Candidate configurations and leakage control

Development-only candidates cross de Bruijn k in {21, 31}, minimum k-mer
support in {2, 3}, and minimum independent fragment support in {3, 4}.
Configuration ranking is:

1. development single-strain false-bubble rate ≤5%;
2. development conserved false-bubble rate ≤5%;
3. development medium/high recall;
4. development 5× sample detection;
5. lower development positive abstention.

Every method receives its own development-calibrated score threshold.
Held-out observations cannot change graph parameters, thresholds, call rules,
or the selected configuration.

## Local bubble evidence

Every candidate record contains:

- independent fragments supporting the alternate path;
- alternate-path continuity, defined as the fraction of path k-mers supported
  by at least the configured minimum count;
- left and right rejoin indicators;
- estimated alternate fraction and adjacent-support variability;
- an explicit abstention reason when evidence is incomplete.

A callable bubble requires at least the configured number of independent
fragments, continuity ≥0.80, both rejoin indicators, and a calibrated score.
Sample presence requires at least three callable non-conserved windows and a
coefficient of variation ≤0.50 for their estimated alternate fractions.

## Frozen held-out advancement gate

Self-unitig v2 advances to the full matrix only if every condition passes:

| Criterion | Threshold |
|---|---:|
| 20×/5× sample detection | ≥5/6 libraries |
| Medium/high branch recall | ≥75% |
| Single-strain false-bubble rate | ≤5% |
| Conserved false-bubble rate | ≤5% |
| Medium/high positive abstention | ≤25% |
| Called true bubbles with ≥3 independent fragments | 100% |
| Called true bubbles with left and right rejoin evidence | ≥90% |
| Median called-true path continuity | ≥0.80 |
| Coordinate-oracle medium/high recall | ≥90% |

If any condition fails, unitig v2 is analyzed as a mechanism experiment and
the complete coverage/abundance/error/strain-distance matrix is not run.

## Statistics

Primary summaries are counts, rates, and AUPRC. Differences between methods
use a paired percentile bootstrap that resamples whole libraries within minor
coverage strata, preserving all nested windows and method pairing. The report
includes 95% intervals and all planned negative results. No window-level
p-value is interpreted as if windows were independent experimental
replicates.
