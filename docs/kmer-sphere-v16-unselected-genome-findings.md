# K-mer sphere V16 unselected natural-genome findings

## Executive conclusion

V16 completed every execution gate but failed the frozen flank-promotion gate.  On
four previously unseen HDE04 genomes and four previously unseen strict-negative
genomes, the frozen flank composite and matched branch-only o6/t6 rule made exactly
the same calls at every depth and context.  Both rescued seven true target libraries
over the production eight-anchor caller, but the flank requirement rejected no
branch-only false call because branch-only made none.

The side-flank feature therefore remains a valid pair-continuity mechanism but has
no demonstrated independent natural-genome discrimination.  The production
`sparse_o8_t8_c050` architecture is retained; flank promotion is closed rather than
advanced to threshold tuning.

![V16 summary](../results/kmer_sphere_v16_unselected_genome_summary.png)

## Frozen confirmatory design

The [preregistration](kmer-sphere-v16-unselected-genome-preregistration.md), panel,
FASTA hashes, 72-library design, callers and gates were committed before marker
construction or read outcomes.  The biological units were eight genomes:

- four new HDE04 members: `GCF_024329925.1`, `GCF_027664145.1`,
  `GCF_050314935.1`, `GCF_052117545.1`;
- four new closest strict negatives: `GCF_019127365.1`, `GCF_019249755.2`,
  `GCF_026015505.1`, `GCF_036938395.1`.

Each positive genome received 0, 0.1, 0.25 and 0.5x target coverage in outside and
10x opposite-neighborhood contexts with two nested technical seeds.  Each negative
genome was simulated at 10x with two seeds.  Whole-genome PE150 fragments were
uniformly sampled and serialized with the V15a model; no reads, pairs, anchors or
libraries were selected by caller response.

Every fold excluded the test accession from both branch and side-flank marker
training.  The marker build scanned the frozen 292-genome catalog and retained
73--117 flank-callable anchors per label/fold from 59,305 candidate markers.

## Execution audit

The four deterministic compute shards materialized and scanned 9,349,202 read pairs.
All frozen execution checks passed:

- 72/72 libraries completed;
- parsed FASTQ pairs equaled the frozen library totals;
- the independent flank scan reproduced every complete branch-count vector;
- all eight test accessions remained excluded from their signatures;
- peak RSS, including marker construction, was 0.962 GB against the 16 GB ceiling.

## Caller comparison

| Target depth | Libraries | Production o8/t8 | Branch-only o6/t6 | Flank composite |
|---:|---:|---:|---:|---:|
| 0x | 16 | 0 | 0 | 0 |
| 0.1x | 16 | 1 | 6 | 6 |
| 0.25x | 16 | 13 | 15 | 15 |
| 0.5x | 16 | 16 | 16 | 16 |

Across the eight 10x strict-negative libraries, every caller made zero label calls.
The branch-only and flank rules therefore had identical sensitivity and specificity:

- branch-only true-library rescues over production: 7;
- flank-composite true-library rescues over production: 7;
- flank target losses relative to branch-only at 0.25/0.5x: 0;
- branch-only negative calls rejected by flank: 0;
- flank strict-negative calls: 0;
- flank 0.5x genome successes: 4/4.

Three of four promotion criteria passed.  The required independent specificity win
failed (`0`, threshold `>=1`).  A clean branch-only result does not count as evidence
that the flank constraint contributed.

## Interpretation across V15b--V16

- V15b showed improved low-depth sensitivity over the eight-anchor production rule,
  but matched branch relaxation produced the same gain.
- V15c and V15e proved that the flank feature genuinely responds to same-pair
  branch--flank association.
- V15d showed that the stricter cross-mate subtype is not consistently available.
- V16 now shows that, in unselected new natural genomes, the genuine mechanism still
  does not change calls relative to matched branch evidence.

Mechanistic validity and decision value are different questions.  The former is now
well supported; the latter is not.

## Decision and next stage

V16 does not support flank promotion.  V17 should therefore freeze and characterize
the robustness envelope of the retained `sparse_o8_t8_c050` caller, not tune the
flank thresholds further.  Side-flank metrics may remain diagnostic output for future
research, but they should not control production calls without new evidence.

The catalog also contains no unused independent HDE06 neighborhood genome, and all
reads remain simulations rather than wet-lab data.  Those limitations reinforce the
decision not to promote.

## Artifacts

- Preregistration: `docs/kmer-sphere-v16-unselected-genome-preregistration.md`
- Frozen contract: `results/kmer_sphere_v16_unselected_genome_contract.json`
- Marker contract: `results/kmer_sphere_v16_flank_marker_contract.json`
- Training-only markers: `results/kmer_sphere_v16_flank_markers.json.gz`
- Validation result: `results/kmer_sphere_v16_unselected_genome_validation.json`
- Figure: `results/kmer_sphere_v16_unselected_genome_summary.png`
- Code: `kmer_sphere_v16_unselected_genome.py`

