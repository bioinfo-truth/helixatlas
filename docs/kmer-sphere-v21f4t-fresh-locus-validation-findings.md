# V21f4t findings: fresh-genome/locus adaptive-caller validation

## Decision

V21f4t failed one frozen conjunctive gate and therefore does not authorize V21g.
The failure is narrow and scientifically useful: the adaptive proposal layer,
selective H1 coverage, ambiguity bound, component width, all artifact controls,
and all operational gates passed.  The only failed metric was unit-macro
H1-conditional component identity, reported as 0.875 against a 0.95 floor.

Post-outcome attribution showed that all 18 complete-observable H1 calls retained
truth in their component set.  Seven of eight genome/locus units emitted at least
one H1 and each of those seven had identity rate 1.0.  The eighth unit emitted no
H1; its two complete-edge cells were both correctly marked
`molecule_or_cycle_ambiguous`.  The frozen aggregator assigned an identity rate of
zero to this undefined conditional stratum, producing 7/8 = 0.875.  This does not
convert the frozen failure to a pass, but it changes the next engineering target:
separate presence coverage from conditional identity and define a stronger
presence-observability label.

## Frozen results

| Endpoint | Result | Gate | Decision |
|---|---:|---:|---|
| Complete genome/locus units | 8 | at least 6 | pass |
| Unit-macro proposal recall | 0.969 | at least 0.90 | pass |
| Unit-macro H1 coverage | 0.548 | at least 0.50 | pass |
| Unit-macro ambiguous rate | 0.396 | at most 0.50 | pass |
| Frozen unit-macro H1 component identity | 0.875 | at least 0.95 | **fail** |
| Pooled H1 component identity | 18/18 | descriptive | — |
| Minimum per-genome proposal recall | 0.875 | at least 0.50 | pass |
| No-target H1 | 0/32 | 0 | pass |
| Systematic-error H1 | 0/16 | 0 | pass |
| Chimera H1 | 0/16 | 0 | pass |
| Control false unique | 0/64 | 0 | pass |
| Median H1 component count | 3 | at most 6 | pass |

Only 31/96 positive cells were complete under the existing edge-observability
definition.  Among them, 18 reached H1, 11 were molecule/cycle ambiguous, one was
H0-sufficient, and one was non-identifiable.  Across all natural positive draws,
proposal recall was 0.3125 and H1 coverage was 0.2083.  These natural rates are
not failures of the complete-observable gates, but they make clear that sparse
sampling remains the dominant end-to-end coverage boundary.

## Presence and identity attribution

The zero-H1 unit was `GCF_009695805.1_v21f4t_1`.  Its two complete-edge cells both
contained the truth path in the proposal frontier, but neither had sufficiently
diverse replicated genome-coordinate/read-cycle evidence to prove that the path
came from a biological strain.  Calling them ambiguous is consistent with the
artifact model; forcing them to H1 merely to repair a macro score would weaken
the key specificity guarantee.

This exposes two distinct observability concepts:

1. **path observability:** all truth-specific sphere edges are present, sufficient
   to assess search/proposal recall;
2. **presence observability:** the truth path also has independent fragment,
   coordinate, and cycle evidence sufficient to distinguish a strain from a
   molecule-specific or systematic artifact.

V21f4t used the first denominator for both proposal and presence.  The next audit
should derive both labels from truth only for evaluation, keep them unavailable
to the caller, and score H1 coverage on presence-observable units while reporting
abstention separately.  Conditional identity should be aggregated only over
units with H1 calls; zero-H1 units belong to the already separate coverage
endpoint, not to identity accuracy.

## Proposal attribution

The adaptive frontier recovered truth in 30/31 complete-edge cells.  The single
miss was an interrupted eight-copy, 0.5x, 220-base-insert cell from
`GCF_026015565.1_v21f4t_1`.  It saturated both the 512 and 768 state bounds.
Post-outcome widening to 1,024, 1,536, 2,048, and 4,096 states remained saturated
and did not recover truth.  Thus this case is not a simple repeat of V21f4r's
small-cap defect; indiscriminate beam growth is unlikely to be the efficient
repair.  It is a focused candidate for event-driven/path-factor proposal or a
fragment-signature reservation rule.

## Controls and operational behavior

- No-target: 28 H0-sufficient, two ambiguous, two non-identifiable, zero H1.
- Systematic error: 14 ambiguous, two H0-sufficient, zero H1.
- Chimera: 13 H0-sufficient, three non-identifiable, zero H1.

Only one of 160 cells triggered adaptive expansion.  There were no false or
missed saturation triggers, no reference candidates, deterministic output, and
peak RSS was 0.338 GiB.  Total runtime was 14.14 seconds, with a 0.051-second
median and 0.819-second maximum per cell.

## Next experiment

V21f4u should be a small evidence-observability and estimand audit before another
fresh validation:

1. formalize path-observable and presence-observable truth labels;
2. re-express coverage, abstention, and conditional identity as non-overlapping
   endpoints without rescoring V21f4t as a pass;
3. test the labels on the eight V21f4t units and fresh technical draws;
4. isolate the one 768-state proposal miss and compare an event-driven
   fragment-signature proposal against naive wider beams;
5. keep all V21g genomes sealed until a newly frozen validation passes.

