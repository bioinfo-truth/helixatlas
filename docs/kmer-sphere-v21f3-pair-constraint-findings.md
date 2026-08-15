# V21f3 findings: joint paired-fragment path constraints

Issue: https://github.com/bioinfo-truth/helixatlas/issues/34

V21f3 **fails its frozen joint exit rule**.  The result supports a narrow part of
the hypothesis—correctly associated fragments move the truth path upward relative
to broken associations—but the present likelihood neither compresses the candidate
space enough nor controls long-path false alternates.  Reserved-heldout outcomes
remain sealed, V21g stays blocked, and no threshold was repaired after outcome
inspection.

## Confirmatory result

The selected development configuration was `joint_pair_w0.050`.  Genomes are the
independent units; loci, fragment regimes, and seeds are nested technical
observations.

| Endpoint | Result | Frozen gate | Pass |
|---|---:|---:|:---:|
| Short-path genome-macro exact | 83.3% | >=80% | yes |
| Short non-repeat exact | 100% | 100% | yes |
| Short no-target false alternate | 0% | <=2% | yes |
| Long pair-informative cells / genomes | 108 / 6 | >=18 / 6 | yes |
| Long correct-link genome-macro exact | 9.7% | descriptive | — |
| Long broken-link genome-macro exact | 11.0% | descriptive | — |
| Correct-minus-broken exact | -1.3 pp | >=+5 pp | **no** |
| Long no-target false alternate | 70.4% | <=2% | **no** |
| All-pairs / one-pair effective-candidate ratio | 0.978 | <=0.80 | **no** |
| Correct-minus-broken truth-top rate | +6.2 pp | >=+5 pp | yes |
| Peak RSS | 0.389 GiB | <=2 GiB | yes |

Correct-link exact recovery was not consistently better across genomes: paired
differences were 0.0, -11.1, +5.0, -7.1, 0.0, and +5.6 percentage points.  The
context gate also failed because donor paths regressed by 7.9 points, although
substitution and tandem-repeat paths changed by +0.7 and +5.4 points.

## What multiple pairs did

With no fragment constraint, the genome-macro probability that geometry alone
ranked truth first was 4.5%.  It rose to 8.0% with all correct pairs, while broken
links fell to 1.8%.  This directional contrast is real in the tested development
panel and explains the passing +6.2-point truth-rank mechanism gate.

The effect is nevertheless too weak.  Correct-link effective candidate fraction
changed from 1.000 with zero pairs to 0.978 with all pairs.  Broken links compressed
more strongly, to 0.955, but predominantly toward the wrong path.  Candidate-space
contraction is therefore not a sufficient endpoint: it must be coupled to truth
retention, calibration, and exact-path recovery.

The current implementation lets a candidate ignore a fragment when both mates do
not map with enough k-mers.  Such a candidate receives zero pair evidence instead
of a background/non-mapping penalty.  Many candidates can consequently escape most
constraints, leaving the joint posterior close to uniform even after many pairs.

## Long-path specificity boundary

The strongest failure is not limited paired information; it is long-path null
calibration.  In the 162 no-target long cells, the graph enumerated a mean of 26.1
complete alternate candidates (range 0–64), and the caller reconstructed an
alternate in 114 cells.  Only 35 were rejected by quality likelihood, six by
independent-fragment support, and seven lacked two complete paths.

The 360 bp search creates many more opportunities for sequencing-error and
recombination paths than the 100 bp V21f2 search.  The locked V21f2 quality and
multiple-testing thresholds did not scale with path count, path length, or graph
branching.  Thus the short-path 0/54 no-target result does not transfer to the long
search space.  This is an algorithmic calibration defect revealed by the new
stratum, not evidence that the no-target data were intrinsically unobservable.

Among eligible positives, abutting fragments recovered 14.6% genome-macro exact,
versus 6.1% for narrow gapped and 5.7% for wide gapped fragments.  A gap is clearly
harder in this implementation; narrowing the 420 bp fragment band from SD 60 to 15
did not rescue performance because candidate escape and false-path ranking dominate
the expected insert-size benefit.

## Observability and scope

Of 162 long positive cells, 108 met the preregistered pair-informative definition.
Failure conditions overlapped: truth was absent from the generated candidate set in
40 cells, 53 had fewer than two truth-informative paired fragments, and four had
fewer than two alternate candidates.  Conclusions about pair ranking apply to the
108 complete observable/pair-informative cells, not to the 54 excluded cells.

The experiment remains synthetic and favorable: one species, development genomes,
known local entrance/exit nodes, supplied library insert parameters, 4x alternate
depth, and constant simulated qualities.  The 83.3% short-path result is preserved,
but neither it nor the small truth-rank gain licenses production path calling.

## Required remediation

The next development version should not merely increase the pair weight.  It needs:

1. a candidate-independent eligible-fragment set, so every relevant pair contributes
   either path likelihood or an explicit background/non-mapping likelihood;
2. a candidate-space-aware null penalty calibrated to path length, branching,
   candidate multiplicity, and graph size;
3. joint sequence, orientation, insert, and quality likelihood per unique fragment,
   with duplicate and chimera/error components;
4. truth-preserving compression endpoints—truth rank/retention and no-target
   calibration in addition to entropy reduction;
5. cached candidate generation, because the complete V21f3 development run took
   roughly 14 minutes despite only 0.389 GiB peak RSS.

Only a new preregistered development version may attempt that remediation.  V21f4 /
Issue #35 now owns that work; V21g / Issue #24 and V22 / Issue #11 remain blocked.

## Artifacts

- frozen contract: `results/kmer_sphere_v21f3_pair_constraint_contract.json`
- complete development rows: `results/kmer_sphere_v21f3_pair_constraint_development.json`
- explicitly post hoc failure audit: `results/kmer_sphere_v21f3_pair_constraint_diagnostic.json`
