# Unitig–Bubble v2 validation findings

## Executive conclusion

Unitig–Bubble v2 passed all nine pre-registered advancement criteria on the
fresh held-out panel. At 20× total coverage with a 5× minor strain, the
self-unitig method detected all six held-out positive libraries, recovered
72 of 72 true local branches, and made no calls in 84 negative window
observations. The corresponding Wilson 95% intervals were 0.610–1.000 for
sample detection at the independent-library level. Branch recall and
specificity are reported as nested window counts rather than treating the 72
or 84 windows as independent replicates. Every called true branch had the
required independent-fragment support, two-sided rejoin evidence, and a
continuity score of 1.0.

This result supports the biological model proposed in the preceding
discussion: strain evidence can be confined to local paths that diverge from
and rejoin a dominant sequence band. Conserved reads do not need to be
assigned to either strain, and globally disconnected reads do not invalidate
a locally supported branch. The result does not yet constitute a whole-genome
strain caller. The simulated reads were already partitioned into known 2 kb
locus windows, so the unresolved problem is how to discover or anchor those
local read sets from an unpartitioned whole-genome mixture.

## Frozen design

The analysis followed the
[pre-registration](unitig-bubble-v2-preregistration.md), which was frozen
before formal detection results were inspected. The HDE06–HDE04 isolate pair
was retained, but all regions used by the earlier 10 kb experiments were
excluded in both genomes. A fresh 26-window panel was divided equally between
development and held-out splits. Each split contained one conserved window
and four low-, four medium-, and four high-divergence windows. All windows
were 2 kb and non-overlapping in both genomes.

The confirmatory design used 20× total coverage, minor coverage of 0× or 5×,
per-base substitution error rates of 0.2% or 1.0%, and three independent
simulation replicates. This produced six positive and six single-strain
libraries in each split. A simulated library, rather than an individual
window, was treated as the independent unit; windows were nested observations.
The smoke-test held-out regions were discarded, and the final held-out panel
excluded both the v1 panel and all smoke-test regions.

Eight graph configurations crossed k-mer lengths of 21 and 31, minimum k-mer
counts of two and three, and minimum independent-fragment counts of three and
four. Configuration and score-threshold selection used development data only.
The selected self-unitig configuration was k = 21, minimum k-mer count = 2,
minimum independent fragments = 4, with a calibrated call threshold of 2.05.
Formal held-out observations did not alter these values or the sample-level
call rule.

## Evidence model

The deployable self-unitig path is a directed, pruned read de Bruijn graph
constructed from the reads and their reverse complements. Edge coverage
defines the dominant local band. A candidate alternate path must diverge from
that band, be supported by independent read fragments, and rejoin it on both
sides. A callable bubble additionally requires path continuity of at least
0.80 and a score above the development-calibrated threshold. A sample is
called present when at least three non-conserved windows contain callable
bubbles and the coefficient of variation of their estimated alternate
fractions is at most 0.50.

Four evidence conditions isolated different failure modes. The no-template
condition used raw read overlap but deliberately lacked an ordering model, so
it could not establish two-sided rejoin evidence. The self-unitig condition
learned ordering from read sequence overlap. The external-reference condition
anchored reads to the HDE06 sequence but did not use the HDE04 sequence or
strain labels. The coordinate oracle used simulator provenance and both
error-free source sequences and therefore represented a privileged
observability ceiling rather than a deployable method.

## Confirmatory held-out results

The no-template condition recovered none of the 72 true branch observations
and detected none of the six positive libraries. Its specificity remained
1.0 because missing rejoin evidence forced abstention. In contrast,
self-unitig, external-reference, and coordinate-oracle each recovered all 72
true branches, rejected all 84 negative observations, and detected all six
positive libraries.

| Evidence condition | True branches | False bubbles | Medium/high recall | Positive libraries |
|---|---:|---:|---:|---:|
| No ordering/template | 0/72 | 0/84 | 0/48 | 0/6 |
| Self unitig | 72/72 | 0/84 | 48/48 | 6/6 |
| External reference | 72/72 | 0/84 | 48/48 | 6/6 |
| Coordinate oracle | 72/72 | 0/84 | 48/48 | 6/6 |

The paired library bootstrap estimated a self-unitig gain over the no-template
condition of 1.00 in medium/high recall, with a percentile interval of
1.00–1.00. External reference minus self-unitig and coordinate oracle minus
external reference were both 0.00, with intervals of 0.00–0.00. The AUPRC
differences among the three ordered conditions were zero to floating-point
precision. These degenerate bootstrap intervals reflect identical outcomes
across a small, simulated panel; they should not be interpreted as proof of
zero difference in broader data.

The formal conserved control produced zero false bubbles in six observations,
but its Wilson upper 95% bound was 0.390 because only one conserved window was
available per held-out library. The larger negative set, which included
single-strain non-conserved windows, produced zero false bubbles in 84 nested
observations. An observation-level Wilson lower bound for that count is 0.956,
but it is descriptive rather than a library-level generalization interval.
Thus the larger set contains more negative sequence contexts, while the
conserved false-positive uncertainty remains wide at the independent-library
level.

## Frozen gate decision

All nine frozen criteria passed. Sample detection was 6/6 against a required
5/6; medium/high recall was 1.00 against 0.75; both single-strain and conserved
false-bubble rates were 0 against 0.05; and medium/high positive abstention was
0 against 0.25. All called true branches met the independent-fragment
requirement, all had both rejoin indicators, median continuity was 1.00, and
oracle medium/high recall was 1.00. The complete stress matrix was therefore
authorized by the pre-registration rather than being run after a failed
mechanism test.

The held-out diagnostic decomposition yielded a signal gap of 0, anchoring
gap of 0, assembly gap of 0, and topology gap of 1. The direct interpretation
is that the new panel contained sufficient branch signal and that de novo
unitig construction matched both reference anchoring and the coordinate
oracle once the relevant local reads were supplied. Raw overlap components
did not supply enough order to prove divergence and rejoin. The topology gap
is partly structural because no-template abstention was explicitly required
when ordering was absent; it demonstrates the value of an ordering model but
is not a fair accuracy contest between two fully deployable callers.

![Held-out method comparison and frozen gate](../results/unitig_bubble_v2_metrics.png)

## Post-gate stress matrix

After the gate passed, the frozen self-unitig method was evaluated across
20× and 100× total coverage, minor coverage of 0×, 1×, 5×, and 10×, both
error rates, three replicates, and all 26 development-plus-held-out windows.
This yielded 1,248 nested window observations. Because the matrix was
conditional on the confirmatory gate, it is descriptive rather than a second
confirmatory data set.

At 20× total coverage, both 5× and 10× minor strains achieved 72/72 branch
calls and 3/3 sample calls at both error rates. At 1× minor coverage, branch
recall fell to 10/72 at 0.2% error and 8/72 at 1.0% error, although the
three-window aggregation rule still called two of three libraries in each
condition. These 1× sample calls therefore indicate sparse but repeated local
evidence, not comprehensive reconstruction of the minor branch.

At 100× total coverage and 0.2% error, 5× and 10× minor coverage again
produced complete branch and sample detection. At 1.0% error, however, branch
recall fell to 19/72 for the 5× minor condition and 45/72 for the 10× minor
condition, even though all three libraries in each condition retained at
least three internally consistent calls. The 100×/1×/1% condition produced no
branch or sample calls. Across the entire matrix, none of 384 negative
observations generated a false bubble.

| Total/minor coverage | 0.2% error branch recall | 1.0% error branch recall | Sample calls at 0.2% / 1.0% |
|---|---:|---:|---:|
| 20× / 1× | 10/72 | 8/72 | 2/3 / 2/3 |
| 20× / 5× | 72/72 | 72/72 | 3/3 / 3/3 |
| 20× / 10× | 72/72 | 72/72 | 3/3 / 3/3 |
| 100× / 1× | 8/72 | 0/72 | 2/3 / 0/3 |
| 100× / 5× | 72/72 | 19/72 | 3/3 / 3/3 |
| 100× / 10× | 72/72 | 45/72 | 3/3 / 3/3 |

The most difficult high-background condition did not fail uniformly across
sequence divergence. At 100×/5×/1% error, recall was 9/24 in both low- and
medium-divergence windows but only 1/24 in high-divergence windows. At
100×/10×/1% error, the corresponding recalls were 14/24, 20/24, and 11/24.
This pattern is consistent with error-fragmented alternate paths: when the
minor path is already more divergent, high background coverage supplies many
major-strain error k-mers while the fixed minor coverage supplies too few
repeated k-mers to preserve a continuous branch.

![Coverage, abundance, error, and divergence stress matrix](../results/unitig_bubble_v2_matrix.png)

## Band width and abundance

The alternate-path coverage fraction behaves as a useful local analogue of
band width, but it is not yet an unbiased abundance estimator. At 20×/5×, the
expected alternate fraction was 0.25 and the median among called true bubbles
was 0.289 at 0.2% error and 0.329 at 1.0% error. At 20×/10×, the expected
fraction was 0.50 and the corresponding medians were 0.462 and 0.437. At
100×/5×, medians were 0.063 and 0.086 against an expectation of 0.05; at
100×/10×, they were 0.113 and 0.118 against 0.10.

The bias becomes severe when only a small selected subset of branches is
callable. For example, 20×/1× has an expected fraction of 0.05, but called
bubbles had medians of 0.158–0.169. This is a conditioning effect: weak
branches are omitted, leaving only locally over-sampled branches. Alternate
fraction is therefore appropriate for cross-locus consistency and abstention
but should not yet be reported as a quantitative strain abundance without a
detection-bias model.

## What the experiment establishes

The experiment establishes that sparse reads do not need to be forced into a
globally dense embedding. Once reads from a homologous local region are
available, their sequence overlaps can be compressed into a dominant unitig
band, and multiple independent fragments can prove the existence of a
rejoining alternate branch. In the frozen 20×/5× regime, this self-generated
ordering was sufficient; an external reference and a coordinate oracle added
no measurable recall. The earlier visual fragmentation problem was therefore
not evidence that the branch signal was absent. It was evidence that direct
read points lacked the local ordering needed to combine sparse observations.

The result also distinguishes branch existence from read assignment. Shared
reads before and after a branch remain compatible with both strains and do
not need to be classified. The strain claim is carried by the alternate path,
its independent fragment support, and its return to the dominant band.
Density before and after the branch is useful as a support and abundance
consistency check, but density alone is not sufficient evidence of a second
strain.

## Limitations and next experiment

The largest limitation is locus pre-isolation. Each graph received reads
simulated from one known 2 kb homologous window. The method has not yet shown
that it can discover the same local bubbles when all reads from complete
genomes are mixed together. A practical v3 pipeline must first create
candidate local bins using either external reference anchors, a pangenome
unitig index, or a self-built global colored de Bruijn graph. The present
external-reference result suggests that reference or pangenome anchoring is a
low-risk first integration path, while the self-unitig result shows that the
final strain evidence need not rely on strain labels.

The current continuity metric is also partially tautological because graph
pruning and the continuity numerator use the same minimum k-mer count.
Version 3 should replace or supplement it with flank-depth uniformity,
edge-support dropout, and a gap-length statistic that are not guaranteed by
construction. The conserved control set must be expanded beyond the six
formal observations, and biological validation should include additional
isolate pairs, real read error profiles, indels, repeats, accessory sequence,
and library-level contamination.

The next decisive experiment should therefore run whole-genome mixtures
through two candidate-locus front ends: an external/pangenome anchor and a
self-built global unitig index. Both should feed the same frozen local-bubble
caller. The primary comparison should be loss of true local bubbles relative
to the current pre-isolated-window ceiling, false bubbles per megabase,
fraction of reads assigned to candidate loci, and compute cost. Conditions
should include 20×/5× as the positive control and 100×/5×/1% as the targeted
stress case. Advancement should require preservation of sample detection
without using simulator coordinates and a materially larger conserved-region
negative panel.

## Reproducibility

The raw validation output is
[`results/unitig_bubble_v2_validation.json`](../results/unitig_bubble_v2_validation.json),
the post-gate statistical summary is
[`results/unitig_bubble_v2_matrix_summary.json`](../results/unitig_bubble_v2_matrix_summary.json),
and the exact panel is
[`results/unitig_bubble_v2_panel.json`](../results/unitig_bubble_v2_panel.json).
The implementation is in
[`unitig_bubble_validation.py`](../unitig_bubble_validation.py), with matrix
summarization and plotting in
[`summarize_unitig_bubble.py`](../summarize_unitig_bubble.py). The formal
validation required approximately 1,133 seconds on the recorded local
environment; hardware and memory metadata are stored in
[`results/unitig_bubble_v2_resources.json`](../results/unitig_bubble_v2_resources.json).
