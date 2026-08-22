# V21v local scaffold-phase consistency merger findings

Issue: [#122](https://github.com/bioinfo-truth/helixatlas/issues/122)

## Decision

Retain the local phase merger. It works on phase-observable synthetic fixtures,
preserves all alternatives under weak or conflicting evidence, and remains
neutral on the V21u replay because that panel contains no alternate fragment
linking two distinct path events.

The next experiment should therefore change the validation geometry rather
than tune the phase weight: construct a separately frozen, phase-observable
short-read challenge with two or more alternate events inside one fragment but
outside one read.

This is revealed-development architecture work, not qualification. The
production caller remains unchanged.

## Evidence boundary

One fragment may contribute one unit of cross-event phase potential. The unit
is divided across all of that fragment's coordinate/phase interpretations.
Consequently, adding coordinate alternatives cannot multiply molecule mass.

Only a link between alternatives in two distinct existing path-event
components is scored. The following remain structural or belong to upstream
plugins and receive no second score:

- one lifted endpoint;
- two endpoints in the same event;
- raw-read sequence support;
- base quality;
- ordinary path-cover growth;
- insert geometry.

The phase potential is soft: a supported alternative pair receives a finite
relative weight and every other finite combination remains present. Equal
conflicting fragment groups therefore remain a multi-explanation class.

## Local inference

```mermaid
flowchart LR
    E1[local event equivalence A] --- P[paired phase factor]
    P --- E2[local event equivalence B]
    E1 --> J[temporary phase-connected local block]
    E2 --> J
    J --> K[bounded local Top-K]
    U[unconnected local blocks] --> L[independent local Top-K]
```

A phase relation connecting two deterministic resolution blocks joins only
those blocks for inference. The relation is evaluated once in the joined block.
Unconnected blocks remain independent; no global strain combination is formed.
The best-first search uses an admissible relation bound and retains at most the
configured local Top-K.

## Targeted mechanism fixtures

| Fixture | Result |
|---|---|
| Three independent fragments favor `A-alt / B-alt` | That existing combination ranks first with phase weight 3 |
| One fragment favors one of four combinations | All four combinations remain materialized |
| Two fragments favor `A-alt / B1`, two favor `A-alt / B2` | Both explanations remain tied |
| One molecule has two coordinate/phase interpretations | Total phase mass remains 1, split 0.5/0.5 |
| Single-end or same-event lift | Neutral; no relation published |
| Exact duplicate scaffold | Collapsed to one physical molecule |
| Reapply identical plugin | Idempotent |
| Input/scaffold order permutations | Exactly invariant |

These fixtures establish a real positive mechanism: multiple paired fragments
can prioritize a phased combination without deleting its competitors.

## Frozen 18 + 18 replay

The unchanged V21u development slice was replayed: technical seed
`2026082103`, `gapped_narrow`, 18 two-strain cells and 18 matched-major-only
shadows.

| Measure | Result |
|---|---:|
| Fully observable truth retained | 10/10 |
| Substitution truth retained | 6/6 |
| Matched-major-only truth retained | 0/18 |
| Positive informative phase molecules / relations | 8 / 8 |
| Matched-major-only informative phase molecules / relations | 8 / 8 |
| Alternate informative phase molecules | 0 |
| Truth rank improved / worsened | 0 / 0 |
| Truth margin changed | 0 |
| Maximum molecule phase mass | 1.0 |
| Maximum complete local hypothesis space | 128 |
| Maximum priority queue | 32 |
| Maximum expanded partial states per cell | 65 |
| Maximum runtime per cell | about 0.018 s |
| Peak RSS | about 0.34 GiB |

All eight phase relations in each arm came from the same major molecules. They
represent matched sequencing-error/event combinations already present in the
major-only shadow. No alternate molecule spans two distinct extracted events.
The correct result is therefore no incremental truth rank or margin change.

This explains why the V21u observation that some bridges shrink cannot be used
as the V21v phase score. Bridge growth came from ordinary read covers; scoring
it again would duplicate sequence evidence. V21v deliberately abstains instead.

## Meaning on the roadmap

V21v completes the missing data-flow layer:

1. V21t constructs local path alternatives from independent reads.
2. V21u registers persistent fragment scaffolds and lifts their endpoints.
3. V21v turns genuinely cross-event endpoint phase into normalized local soft
   factors and merges phase-connected blocks exactly once.

What remains unproven is biological gain under observable phase evidence. The
current replay was designed around truth-edge observability, not two-event
fragment phasing, so it cannot answer that question.

## Next experiment

Use matched physical simulation rather than a permutation null:

- place two or three alternate events farther apart than one read but within
  the fragment insert distribution;
- generate multiple independent alternate fragments that bridge the event
  pairs;
- match major-only controls on genome, event coordinates, coverage, quality,
  insert distribution, and random-number schedule;
- include equal conflicting phased haplotypes to verify multi-explanation
  behavior;
- vary event separation, alternate abundance, insert dispersion, and number of
  phase-informative molecules;
- freeze unseen seeds before measuring truth combination rank, local margin,
  no-target safety, and local state size.

The success condition is not a hard presence threshold. It is monotone local
contraction: additional consistent fragments should increase the relative
weight of the supported path combination, conflicting fragments should retain
multiple explanations, and no candidate should be created or deleted.
