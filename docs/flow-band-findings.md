# Flow–Band local-branch validation

## Decision

Flow–Band v1 is **not validated as a general strain-presence caller**. The
experiment supports the narrower biological claim that strain evidence should
come from repeated local branches rather than from forcing shared whole-genome
reads into isolate-specific clusters. The full detector was extremely
conservative on held-out genomic windows: it made no branch calls in conserved
windows or single-isolate libraries and every called branch was a true branch.
Its sensitivity was nevertheless inadequate. Only 43.4% of confirmatory
branches were recovered, and sample-level detection was 50.0% at 5× minor
coverage and 66.7% at 10× minor coverage, both below the pre-registered 90%
requirement.

The most useful result is conditional. At 100× total coverage, all 12
confirmatory libraries containing 5× or 10× of the minor isolate were called,
including the 1% substitution-error conditions. At 20× total coverage, none of
the six 5× libraries were called, only two of three 10× libraries were called
at 0.2% error, and no 10× library was called at 1% error. Thus absolute minor
coverage alone did not determine success. Dense support before and after a
branch was also necessary for the local read graph to remain connected.

![Condition-stratified Flow–Band results](../results/flow_band_conditions.png)

## Why the natural-isolate design changed

The initial plan treated DSM 18205–HDE06 as development data and DSM
18205–HDE04 as an independent holdout. A pre-run sequence audit showed that
their 10 kb anchored neighborhoods were mostly highly divergent: median
canonical 21-mer divergence was approximately 0.90 rather than the shared
trunk expected of closely related strains. Those pairs would test separation
of distant genomic neighborhoods, not the user's hypothesis about
indistinguishable trunk reads and local strain branches.

HDE06 and HDE04 contain both near-identical local tracts and strongly divergent
tracts. The final panel therefore uses this pair and partitions the genome into
32 mutually disjoint 10 kb windows. The central 2 kb of each window is the
random paired-end read interval. Development and holdout each contain four
conserved, four low-divergence, four medium-divergence, and four
high-divergence windows. This is a genuine genomic-region holdout, but it is
not a held-out-isolate test. That limitation is explicit in the result file.

## Experimental design

The study contains 96 independent simulated libraries: two genomic splits,
two total coverages (20× and 100×), four absolute minor-isolate coverages (0×,
1×, 5×, and 10×), two substitution-error rates (0.2% and 1%), and three random
seeds. Reads are PE150 with fragments sampled from 350 ± 30 bp. The 0×
condition measures false splitting, 1× is exploratory, and 5× and 10× are
confirmatory. Holding minor coverage fixed while changing total coverage
separates the effect of absolute branch support from relative abundance.

Reads were represented by either single canonical k=15 CountSketch features or
the prior k=15 plus order-lite representation, followed by the same fixed
128-dimensional projection. Detection was performed in this 128-dimensional
space, not in a two-dimensional UMAP. Within overlapping 300 bp bins spaced
150 bp apart, a 10-nearest-neighbor graph was constructed. Components
containing at least four reads supplied a detached-density estimate. Centroid
separation and the second-to-first singular-value ratio supplied transverse
bandwidth. Two-bin persistence and abundance stability supplied the flow term,
and paired-end links supplied the final mate-consistency term.

The four nested ablations were density alone, density plus bandwidth, density
plus bandwidth and flow, and the same detector with paired-end consistency.
All score thresholds were learned from development windows while enforcing at
least 95% development specificity, then frozen before held-out evaluation.
The sample-level strain rule required at least three distinct called branch
loci with a coefficient of variation no greater than 0.5 in inferred minor
abundance. Truth strata were not used by this aggregation rule.

This experiment uses an ordered local-bin scaffold obtained from simulation
coordinates. Strain labels and truth divergence were evaluation-only, but the
bin scaffold is an oracle localizer. Consequently, the study validates the
statistics conditional on a correctly discovered and ordered local
neighborhood; it does not solve whole-genome locus discovery or de novo
ordering.

## Held-out results

The complete order-lite detector achieved a pooled branch AUPRC of 0.695,
compared with 0.554 for density alone. The stratified library bootstrap
estimated a pooled AUPRC gain of 0.140 with a 95% interval of 0.107–0.170.
Adding bandwidth alone produced only a small increase to 0.572, flow increased
it to 0.601, and paired-end consistency produced the largest increase. At the
frozen operating point, the full detector had 100% precision, 43.4% recall
(95% stratified library-bootstrap interval 41.3%–45.1%), and 100% specificity.

The pooled AUPRC gain needs a qualification. Within the 24 confirmatory
mixed-isolate libraries, median AUPRC was 0.839 for density alone and 0.833 for
the full detector. The median paired difference was −0.048, and a one-sided
paired Wilcoxon test did not support an improvement (*p* = 0.819). The pooled
gain therefore reflects better score comparability across coverage and error
conditions, not better within-library ranking. It satisfies the literal
pre-registered pooled-AUPRC criterion but is not strong evidence that every
added term improves discrimination.

Branch recovery increased monotonically with natural divergence. Across
confirmatory conditions, the call rate was 0% in conserved windows, 25.0% in
low-divergence windows, 39.6% in medium-divergence windows, and 65.6% in
high-divergence windows. This gradient is biologically coherent: shared reads
remain on the trunk, while sufficiently separated local sequences create
detectable branches.

| Total coverage | Error | Minor 0× | Minor 1× | Minor 5× | Minor 10× |
|---:|---:|---:|---:|---:|---:|
| 20× | 0.2% | 0/3 | 0/3 | 0/3 | 2/3 |
| 20× | 1% | 0/3 | 0/3 | 0/3 | 0/3 |
| 100× | 0.2% | 0/3 | 0/3 | 3/3 | 3/3 |
| 100× | 1% | 0/3 | 0/3 | 3/3 | 3/3 |

The 100× sample-level result remains positive at 1% error because the
three-locus aggregation rule tolerates missed individual branches. Window
recall at 100× and 5× minor coverage fell from 97.2% at 0.2% error to 41.7% at
1% error, yet every library still retained at least three consistent loci. At
20×, the graph was too fragmented for the persistence rule, even when the
minor isolate had the same absolute 5× coverage. This directly supports using
the density of the incoming and outgoing trunk, not minor abundance alone, as
part of a branch call.

The estimated relative abundance had a median absolute relative error of
19.0%, passing the 25% criterion. The numerically identical median flow error
of 19.0% failed its stricter 15% criterion. Median localization error was
150 bp, exactly at the pre-registered limit. Natural high-divergence windows
often contain broad plateaus rather than a unique branch point, so the
argmax-based localization statistic can choose an arbitrary point on a
plateau. The technical pass should therefore be treated as weak and requires a
region-based definition in the next experiment.

The single-k representation slightly outperformed order-lite in this detector.
Its full-model AUPRC was 0.712, recall was 46.5%, and sample-level detection at
5× was 58.3%, compared with 0.695, 43.4%, and 50.0% for order-lite. Ordered
within-read features improved the earlier densely tiled mechanism benchmark
but did not improve this graph detector. The representation choice should
therefore remain task-specific rather than treating order-lite as universally
superior.

## Pre-registered decision table

| Criterion | Observed | Required | Result |
|---|---:|---:|---|
| Sample detection at minor coverage ≥5× | 50.0% worst case | ≥90% | Fail |
| Single-isolate specificity | 100% | ≥95% | Pass |
| Medium/high branch recall | 52.6% | ≥80% | Fail |
| Branch precision | 100% | ≥90% | Pass |
| Conserved-window false split | 0% | ≤5% | Pass |
| Median flow error | 19.0% | ≤15% | Fail |
| Median relative-abundance error | 19.0% | ≤25% | Pass |
| Median localization error | 150 bp | ≤150 bp | Pass, boundary |
| Pooled AUPRC gain over density | +0.141 | ≥0.10 | Pass, qualified |

Six of nine individual criteria passed, but the pre-registered decision
required all criteria. The experiment is therefore negative overall. The
specificity result is encouraging but imprecise: no single-isolate sample was
called among 12 libraries, corresponding to a 100% point estimate with a
Wilson 95% interval of approximately 75.8%–100%.

## Interpretation and next experiment

The user's conceptual correction is supported. Reads shared by similar strains
should not be classified, and the detector did not split conserved windows.
Local divergence, persistent band width, and paired links can provide highly
specific strain evidence. Multiple local branches also rescue sample-level
calls when many individual windows are missed. What failed was sensitivity,
especially where the trunk on both sides of a branch was sparsely sampled or
sequencing error weakened overlap edges.

The next iteration should explicitly estimate incoming and outgoing trunk
density before applying a branch threshold. Component size should be normalized
against local effective coverage, and mate links should participate in graph
construction before components are identified rather than acting mainly as a
post hoc score. The confirmatory target should be the difficult 20×/5× and
20×/10× conditions. Only after passing those should the ordered-bin oracle be
removed and replaced with a de novo overlap/assembly scaffold. A third,
genuinely close isolate must then be reserved as an external biological
holdout.

## Reproduction

From the repository root, run:

```bash
uv sync --locked
scripts/download_whole_genome_panel.sh
uv run python -m unittest
uv run python flow_band_validation.py
uv run python summarize_flow_band.py
```

The full run took 919.4 seconds on the recorded eight-core Apple M1 system.
Machine-readable observations, thresholds, pass/fail decisions, and
condition-stratified statistics are in
[`results/flow_band_validation.json`](../results/flow_band_validation.json)
and
[`results/flow_band_statistics.json`](../results/flow_band_statistics.json).
