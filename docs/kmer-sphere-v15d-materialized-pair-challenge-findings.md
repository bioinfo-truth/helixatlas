# K-mer sphere V15d materialized-pair challenge findings

## Executive conclusion

V15d stopped at its preregistered feasibility gate before mate perturbation or
caller comparison.  All 16 frozen 0.5x source FASTQs were scanned, covering four
held-out genomes, both mixture contexts and two technical seeds.  Only 12/16
sources contained six distinct eligible branch anchors balanced as three strict
cross-mate left links and three strict cross-mate right links; the frozen threshold
was 16/16.  Four sources were infeasible, so no post-outcome lowering, pooling or
source substitution was permitted.

This is a useful negative design result.  V15c proved the pair-continuity logic on
ideal controlled sequences, but V15d shows that its stricter physical form--a
fully phased branch contained in one mate with side-flank evidence exclusively in
the other--is not consistently available at 0.5x.  The proposed perturbation test
therefore cannot support or reject the caller.  No V15d caller performance result
exists, and no production change is authorized.

![V15d feasibility](../results/kmer_sphere_v15d_materialized_pair_summary.png)

## Two-stage frozen design

The [preregistration](kmer-sphere-v15d-materialized-pair-challenge-preregistration.md)
froze source selection and pair eligibility before candidate extraction.  The
source panel contained:

- all 16 V15b-heldout positive FASTQs at 0.5x: four genomes × two contexts × two
  seeds;
- four V15b-heldout 10x strict-negative FASTQs as prospective donor backgrounds;
- immutable V14 branch signatures, V15b side-flank markers and both frozen rules;
- FASTQ paths and SHA-256 checksums.

The intended second freeze required six distinct eligible anchors per source,
three linked to the left side flank and three to the right.  Each source would then
produce intact, mate-rotated and strict-negative-mate-replaced 1,000-pair mini-
libraries.  The contract explicitly required every source to be feasible before
any such library could be generated.

The source FASTQ library was the paired block.  Genomes were the four biological
units; contexts and seeds were nested technical conditions.  Reads and candidate
pairs were measurements, not independent biological replicates.

## Strict cross-mate eligibility

V15d deliberately imposed stronger physical evidence than V15b's aggregate link
metric.  An eligible pair required:

1. exactly one target branch anchor phased by at least two branch-marker islands;
2. all branch-phasing evidence in one mate;
3. no side-flank link within that branch-bearing mate;
4. exactly one left or right link supplied by the opposite mate;
5. no opposite-label branch count; and
6. exact agreement when the pair and isolated branch mate were rescanned.

This makes mate rotation interpretable: the branch-bearing read remains unchanged,
so only its association with the side-flank mate is manipulated.  It is also a
rarer event than the V15b definition.

## Candidate inventory

V15d parsed 2,116,608 paired reads and recovered 137 unique eligible
anchor/side opportunities across the 16 sources.  Candidate strings retain the
V15a materialized substitutions, orientations and gzip round trip; every stored
read is checksum-recorded.

| Label/context | Feasible source FASTQs | Required |
|---|---:|---:|
| HDE04 + outside background | 3/4 | 4/4 |
| HDE04 + 10x HDE06 | 4/4 | 4/4 |
| HDE06 + outside background | 3/4 | 4/4 |
| HDE06 + 10x HDE04 | 2/4 | 4/4 |
| **Total** | **12/16** | **16/16** |

The four failures were:

| Genome/context/seed | Left anchors | Right anchors | Limiting side |
|---|---:|---:|---|
| Ncuspy 516, outside, seed 1 | 4 | 1 | right |
| Y7XP, outside, seed 0 | 3 | 2 | right |
| 1A8_2, 10x HDE04, seed 0 | 1 | 4 | left |
| 1A8_2, 10x HDE04, seed 1 | 0 | 6 | left |

The challenged 1A8_2 cell is especially informative.  Both seeds contain abundant
right-side opportunities but at most one strict left cross-mate opportunity.  This
is a reproducible direction imbalance, not merely one source with five total hits.

## Why this differs from V15b

V15b defined a side link when the same read pair contained any branch marker and a
side-flank marker for the same anchor.  Its branch call was evaluated separately
from the link arrays.  A side-linked anchor therefore did not have to satisfy all
of the following within that same pair:

- two branch islands;
- branch phasing confined to one mate; and
- side-flank evidence confined to the opposite mate.

V15d required all three so that replacing or rotating the opposite mate could not
accidentally remove the branch evidence itself.  The resulting 12/16 feasibility
does not contradict V15b's 16/16 0.5x target calls.  It shows that “branch present
somewhere in the library” plus aggregate side links is not equivalent to six
directly manipulable cross-mate branch--side-flank pairs.

This distinction should remain explicit in future terminology:

- **side-flank continuity signal**: V15b's same-pair marker linkage aggregated
  across anchors;
- **strict cross-mate continuity signal**: V15d's fully phased branch in one mate
  connected to its side flank through the opposite mate.

## Frozen gate decision

| Gate | Result | Threshold | Status |
|---|---:|---:|---|
| Source FASTQs scanned | 16/16 | 16 | pass |
| Balanced six-anchor sources | 12/16 | 16 | fail |
| Infeasible sources | 4 | 0 | fail |
| Peak RSS including inventory scan | 0.464 GB | below 16 GB | pass |

Accordingly:

- `mate_perturbation_authorized=false`;
- `mate_perturbation_performed=false`;
- `caller_comparison_performed=false`;
- `v15d_primary_design_feasible=false`; and
- `promote_caller=false`.

Running only the 12 feasible sources would condition the result on observed link
availability and remove the most asymmetric challenged cell.  Pooling seeds,
lowering the per-side minimum or switching sources after inventory inspection would
also be post hoc.  None was done.

## Interpretation and next direction

V15d narrows the scientific conclusion from V15c:

- pair topology is a valid logical discriminator under controlled construction;
- strict cross-mate evidence is observable in most 0.5x libraries;
- it is not stable across every held-out genome/context/seed at 0.5x; and
- the strongest failure is directional, suggesting local orientation, fragment
  placement and insert geometry matter in addition to aggregate branch bandwidth.

The next experiment must be separately frozen.  Two defensible alternatives are:

1. **Scanner-matched perturbation:** use the exact V15b same-pair link definition
   and select transformations only when branch-count vectors are prospectively
   verified to remain invariant.  This tests the deployed feature rather than a
   stricter cross-mate surrogate.
2. **Higher-depth physical-link audit:** materialize new 1x/2x libraries with an
   insert-size distribution, retain strict cross-mate eligibility and ask whether
   every biological unit acquires stable three-per-side coverage.

The first alternative is the more direct next test of incremental caller value.
Neither should reuse the V15d 12/16 subset as if it were a fresh representative
panel.

## Reproducible artifacts

- Preregistration: `docs/kmer-sphere-v15d-materialized-pair-challenge-preregistration.md`
- Frozen source panel: `results/kmer_sphere_v15d_materialized_pair_panel.json`
- Candidate inventory: `results/kmer_sphere_v15d_materialized_pair_inventory.json.gz`
- Feasibility-stop contract: `results/kmer_sphere_v15d_materialized_pair_contract.json`
- Complete stop result: `results/kmer_sphere_v15d_materialized_pair_validation.json`
- Summary figure: `results/kmer_sphere_v15d_materialized_pair_summary.png`
- Code: `kmer_sphere_v15d_materialized_pair_challenge.py`
- Tests: `test_kmer_sphere_v15d_materialized_pair_challenge.py`
