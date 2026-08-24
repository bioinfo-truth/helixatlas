# V21z.2 natural-repeat re-freeze findings

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/126>

## Decision

**V21z.2 does not pass.** With the runner geometry corrected (every informative
molecule realizes the frozen 210 bp insert) and the two non-transferring
secondary gates re-derived before outcomes, the unchanged V21y max/OR phase
mechanism still fails four of 26 gates on six fresh complete RefSeq genomes.
The decision is `stop_for_algorithm_or_resource_review`. V19 remains the
released baseline; no prior frozen result is changed.

This is the clean result V21z was meant to produce: the failures are genuine
natural-repeat representation boundaries, not the runner-layout artifact that
confounded V21z.

## Why this supersedes V21z's diagnostic optimism

The V21z insert-faithful diagnostic recovered 12/12 informative rows on the
*revealed* V21z panel. Those six loci were not representative of the difficulty
range. Re-freezing on six fresh genomes surfaced harder natural repeats, so the
correct-geometry run now fails where the revealed panel passed. This is exactly
why revealed panels are development material and fresh genomes matter.

## Frozen changes from V21z

- six fresh genomes (Thalassotalea, Acidobacterium, [Mycoplasma], Wolbachia,
  Croceimicrobium, Planococcus), ANI-disjoint from all history and from the
  revealed V21z panel;
- geometry frozen as an invariant: near/far molecules realize insert 210 exactly;
- placement gate re-derived as `2 * reads_per_arm * copy_multiplicity + 2 = 18`
  instead of the synthetic fixture's 4;
- unique-coordinate gate decomposed into phased-truth-unique plus factor
  contribution (mass == 1, evaluated once) instead of requiring total margin
  gain to equal the factor weight.

## Result

| Gate | Outcome |
| --- | --- |
| geometry invariant (all inserts 210) | held |
| re-derived placement bound (18) | passed; max 4 placements |
| local space / queue / runtime / RSS | passed; 32 / 28 / 0.0052 s / 0.31 GiB |
| all safety, invariance, redundancy, unlinked, mass, regression gates | passed |
| `all_requested_events_observable` | **failed**: Wolbachia and Planococcus truth assignment absent |
| `informative_opposite_geometry_converges` | **failed**: those two plus Acidobacterium (rank 1, two-way tie, margin 0) |
| `matched_major_only_safe` | **failed**: Wolbachia (4), Planococcus (2), Acidobacterium (1) alternate events with zero designed mutation |
| `unique_coordinate_phased_truth_unique` | **failed**: Wolbachia (4-way), Planococcus/Acidobacterium/[Mycoplasma] (2-way) ties |

Three loci pass the informative gate uniquely (Thalassotalea, [Mycoplasma],
Croceimicrobium, margins log(20)=2.9957 or log(4)=1.3862).

## Mechanisms of the genuine failures

1. **Carrier-internal ambiguity (major-only safety).** Natural exact repeats
   and their flanks contain k-mers that map to more than one carrier position,
   so even reads drawn entirely from the major context produce alternate path
   events. The representation is being faithful; the frozen major-only-safety
   gate assumed globally aperiodic carriers, which V21y's synthetic fixtures
   were and natural loci are not.

2. **Truth assignment failures (Wolbachia, Planococcus).** The controlled
   mutations do not produce a unique truth walk in these natural carriers;
   the frozen truth-assignment rule requires exactly one truth-matching
   alternative per event and reports absence.

3. **Non-unique resolution.** Even where truth is rank 1, natural unique
   replacement segments share k-mers with other carrier regions, leaving two to
   four tied best hypotheses.

Per-molecule phase mass stayed <= 1.0 and every factor/relation was evaluated
once everywhere, so these are representation/observability boundaries, not a
double-counting or mass regression.

## Roadmap meaning

The V21y phase-quotient mechanism, validated on controlled synthetic fixtures,
does **not** generalize to arbitrary natural repeats even after correcting the
runner geometry. The next preregistered design must address natural
carrier-internal ambiguity before anything else: explicit k-mer multiplicity
scoping of path events, and a truth-observability criterion defined over
natural carriers rather than one-event-per-mutation. V19 remains the released
baseline; this panel is revealed development material and is not reused as a
fresh holdout.
