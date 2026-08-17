# V21f4n findings: multi-locus repeat-state generalization

Issue: https://github.com/bioinfo-truth/helixatlas/issues/52

## Outcome

V21f4n is an informative failure. The frozen V21f4m repeat-state mechanism did
not meet its 95% truth-class coverage or 90% replicated-event control gates on a
four-genome, eight-locus expansion, so it does not authorize V21g or reserved
heldout access. It nevertheless preserved 0/64 no-target H1 reports, covered the
true repeat copy number in all 27 flow-identifiable perfect-repeat cells, used no
reference candidates, and stayed below the 2-GiB memory limit.

The primary failure is earlier than repeat denoising. Among 87 completely
truth-edge-observable positive cells, 29 never passed the H0/H1 presence layer.
When H1 did pass, truth was present in a denoised class in all 58/58 cells and its
class ranked first in 53/58. The one-locus V21f4m denoising signal therefore
generalizes conditionally, but the full caller does not yet generalize as a
high-sensitivity repeat caller.

```mermaid
flowchart LR
    A[192 positive cells] --> B[87 fully truth-edge observable]
    B --> C[58 H1 reports]
    C --> D[53 truth class ranked first]
    D --> E[50 exact top representatives]
    A -. natural sampling loss .-> F[105 incompletely observable]
    B -. presence-layer loss .-> G[29 H0 / non-identifiable]
    C -. denoised ranking loss .-> H[5 truth class below top]
```

Factor cells and seeds are nested technical observations; the eight independent
biological units are source-genome by locus. The funnel is therefore descriptive,
not 192 independent biological replicates.

## Frozen gate results

| Metric | Development | Internal validation | Gate | Result |
|---|---:|---:|---:|---|
| Completely observable cells | 39/96 | 48/96 | at least one genome/locus | pass |
| Truth-class top among complete | 27/39 (69.2%) | 26/48 (54.2%) | >=95% | fail |
| No-target H1 reports | 0/32 | 0/32 | <=2% | pass |
| Flow-identifiable perfect cells | 13 | 14 | descriptive count | — |
| Copy credible-set coverage | 13/13 | 14/14 | >=90% | pass |
| Median copy-set width, 0.5x -> 2x | 6.5 -> 5.0 | 5.0 -> 5.0 | nonincreasing | pass |
| Peak RSS | 0.309 GiB | shared run | <=2 GiB | pass |

The deterministic singleton, duplicate-error, equivalence-class, zero-reference,
and resource controls passed. The replicated-event control failed for the
molecule-identity reason described below.

## Where the sensitivity was lost

The post-hoc audit replayed the frozen caller without changing any threshold. Of
the 29 completely observable cells that did not report H1:

| Failure layer | Cells | Interpretation |
|---|---:|---|
| No distinct complete residual path | 17 | Observed truth edges did not assemble into a second complete path under the frozen bounded search/support rule. |
| No distinct residual frontier | 8 | A complete major path existed, but no distinct residual path reached conditional identity ranking. |
| Residual path did not pay complexity | 4 | A distinct candidate existed, but replicated residual support did not exceed its description-length cost. |

“All truth edges observed” means every required 21-mer edge appeared at least
once somewhere in the reads. It does not mean every alternate-specific edge had
two independent fragments, nor that those observations were jointly linked into
one coherent entrance-to-exit traversal. The presence layer deliberately requires
both. This explains why complete observability can coexist with H0 sufficiency;
the result is an algorithmic sensitivity boundary within the observable subset,
not evidence that the reads contain no truth signal.

The loss decomposes into three distinct sources:

- Natural sampling: 105/192 positives were not completely truth-edge observable.
- Presence/search: 29/87 completely observable positives did not reach H1.
- Conditional identity: after H1, truth was never absent from all denoised
  classes, but its class ranked second or third in 5/58 cells.

Thus the next algorithmic target is the presence/search layer. Retuning the
repeat denoiser alone cannot recover the largest failure block.

## Conditional denoising result

Across the 58 completely observable H1 cells:

| Quantity | Result |
|---|---:|
| Truth present in some denoised class | 58/58 (100%) |
| Truth class ranked first | 53/58 (91.4%) |
| Exact truth used as top representative | 50/58 (86.2%) |
| Truth absent after denoising | 0/58 |

The three-cell gap between top-class truth coverage and exact top representation
is the intended equivalence-class boundary: a top class can contain truth while
another observationally equivalent member supplies its representative. The five
ranking failures, concentrated in only three of eight loci, show that center and
class-mass selection still need a locus-robust treatment; they do not overturn
the broader finding that denoising preserved the generated truth whenever H1
provided a frontier.

## Depth, geometry, and locus context

The balanced fractional screen was not a full factorial, so factor comparisons
are descriptive and interactions are aliased.

| Factor | Complete observability | Truth class top given complete | Exact top given complete |
|---|---:|---:|---:|
| Alternate depth 0.5x | 24/96 (25.0%) | 11/24 (45.8%) | 10/24 (41.7%) |
| Alternate depth 2x | 63/96 (65.6%) | 42/63 (66.7%) | 40/63 (63.5%) |
| Insert mean 220 | 60/96 (62.5%) | 40/60 (66.7%) | 38/60 (63.3%) |
| Insert mean 420 | 27/96 (28.1%) | 13/27 (48.1%) | 12/27 (44.4%) |

Higher alternate depth improves both seeing the local truth graph and passing
the replicated-path decision. In this fixed 600-bp local simulation, 220-bp
fragments also outperform 420-bp fragments because overlapping mates directly
sample more of the 160-bp scored corridor; the nominally wider insert does not
automatically provide useful linkage when much of the fragment is unsequenced.

Conditional truth-class coverage varied from 27.3% to 87.5% across the eight
loci. Motif length, quality profile, topology, and copy count alone did not explain
that spread. Local graph context and whether the bounded residual proposal can
connect supported blocks remain material.

## Copy-number and uncertainty result

All 27 perfect-repeat cells that produced an identifiable flow state covered the
generated copy count in their 95% credible set. Median width contracted from 6.5
to 5.0 copies with depth in development and remained 5.0 at both depths in
internal validation. This is a useful calibrated-abstention signal, but it is
conditional on presence, a perfect tandem motif, and flow identifiability. It is
not 27/27 coverage across the full positive panel.

Interrupted repeats often returned no exact-tandem flow state, as intended. Their
path identity remains reportable separately from exact repeat-copy inference.

## Exact-duplicate boundary

The new preprocessor correctly reduced two byte-identical R1/R2/quality records
to one effective molecule and prevented a duplicated sequencing error from
satisfying the two-fragment event threshold. The frozen replicated-event control
also used two byte-identical full-read observations, so the same conservative
rule reduced a true replicated event to one molecule and failed the retention
gate.

This is not resolvable from those FASTQ records alone: two identical read pairs
can be PCR/optical duplicates or two independent molecules sampled at the same
start. A separate regression confirms that two overlapping but non-identical
molecules supporting the same event are retained. Production handling therefore
needs an explicit molecule-identity policy, preferably UMI and alignment/start-end
metadata when available; exact sequence identity alone cannot simultaneously
guarantee duplicate rejection and retention of all genuine identical molecules.
No primary simulated panel cell happened to contain an exact duplicate, so this
control failure did not cause the 29 presence-layer failures.

## Decision and next improvement

V21f4n freezes the current boundary and does not authorize tuning on internal
validation, opening reserved heldout genomes, or advancing to V21g. The next
experiment should remain inside the development block and change one layer:

1. represent residual evidence as fragment-supported path blocks on the sphere;
2. join blocks using physical pair order and insert compatibility;
3. allow several pairs to complete one coherent alternate traversal even when
   not every alternate-specific edge is independently repeated;
4. retain quality-aware singleton rejection and the frozen 0/64 no-target
   specificity benchmark;
5. separate `unknown`, `duplicate`, and `independent` molecule identity instead
   of treating exact sequence equality as a universal duplicate label.

Success should be measured first on the 29 fixed, completely observable failures,
then on all development loci under a newly frozen contract. A positive signal is
an H1 gain without increasing matched no-target reports; only then should a new
internal-validation block be run.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4n-repeat-generalization-preregistration.md`
- implementation: `helixatlas_path/repeat_generalization.py`
- experiment driver: `kmer_sphere_v21f4n_repeat_generalization.py`
- post-hoc audit: `kmer_sphere_v21f4n_repeat_attribution.py`
- frozen contract: `results/kmer_sphere_v21f4n_repeat_generalization_contract.json`
- primary result: `results/kmer_sphere_v21f4n_repeat_generalization_development.json`
- attribution result: `results/kmer_sphere_v21f4n_repeat_generalization_attribution.json`
