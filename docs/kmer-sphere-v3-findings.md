# Whole-genome k-mer sphere v3 validation findings

## Executive conclusion

K-mer sphere v3 did **not** pass its frozen advancement gate, so the panel was
not expanded to additional isolate pairs or a larger matrix.

The candidate-locus frontends solved a real part of the problem. On three
independent held-out 20x/5x HDE06--HDE04 libraries, the external-pangenome
frontend assigned a mean 97.2% of truth-window fragments to the correct local
neighbourhood and retained 36/36 coordinate-ceiling bubbles. The
reference-free global unitig index assigned 50.4% and retained 34/36. Both
frontends detected all 3/3 positive libraries, with median across-locus
alternate-fraction coefficients of variation (CVs) of 0.220 and 0.237.

However, a supported local branch was not specific enough to prove a strain
was present. In the held-out HDE06-only libraries, the external and
reference-free frontends produced median 26.30 and 60.13 deduplicated false
bubbles per callable megabase, versus the frozen limit of 0.50. The false
branches repeated across all three libraries. At 100x/5x with 1% error, both
frontends retained many ceiling-positive local bubbles, but neither made a
sample call in any of the three libraries because abundance estimates became
inconsistent across loci. These results validate whole-genome candidate
assignment and local branch preservation, but reject the current global
strain-calling rule.

## Frozen design and leakage boundary

The [preregistration](kmer-sphere-v3-preregistration.md) was frozen before v3
detector output was inspected. All v1, v2 smoke, and v2 confirmatory regions
were excluded in both genomes. Twelve new development and twelve new held-out
2 kb windows were chosen from low, medium, and high natural HDE06--HDE04
21-mer divergence strata. The whole major-only genome, rather than a small
set of conserved windows, supplied the negative control.

The detector received complete, ungrouped paired-end libraries. The simulator
stored strain, contig, and fragment interval in a separate provenance object;
algorithm-facing `ReadRecord` instances contained unknown strain and
coordinate values. Provenance was used only for the coordinate ceiling and
post-call scoring.

Two frontends were frozen:

1. The external-pangenome frontend indexed canonical minimizers from
   overlapping 2 kb HDE06 bins. HDE06 sequence was used only for anchoring and
   was not supplied to the local caller.
2. The reference-free frontend built an undirected minimizer-transition graph
   from an independent, unlabeled 8x HDE06 training library, removed
   transitions with support below two, compressed degree-2 paths into
   unitigs, and indexed overlapping unitig chunks. It was reference-free at
   inference, but not de novo discovery from a single sample.

Paired reads voted jointly for chunks. One mapped mate could propagate its
unmapped mate, and two mate-supported chunks could bridge at most one missing
chunk. Both frontends then used exactly the same no-template frozen local
caller: `k21_c2_f4`, score >=2.05, alternate-path continuity >=0.80, at least
four independent fragments, and two-sided rejoin. Calls within 2 kb were
deduplicated before false-bubble counting.

## Held-out results

The independent unit was a whole-genome simulated library (`n=3` per
condition); truth windows were nested observations.

| Condition | Frontend | Truth-read assignment | Pooled bubble retention | Sample calls | Median abundance CV | Median band-width CV |
|---|---|---:|---:|---:|---:|---:|
| 20x/5x, 0.2% error | External pangenome | 0.972 | 36/36 (1.000) | 3/3 | 0.220 | 0.684 |
| 20x/5x, 0.2% error | Reference-free unitig | 0.504 | 34/36 (0.944) | 3/3 | 0.237 | 0.386 |
| 100x/5x, 1% error | External pangenome | 0.990 | 25/26 (0.962) | 0/3 | 0.779 | 0.382 |
| 100x/5x, 1% error | Reference-free unitig | 0.519 | 18/26 (0.692) | 0/3 | 0.691 | 0.339 |

At standard positive coverage, the external frontend exceeded the
reference-free frontend by a paired-library mean 0.468 in truth-read
assignment coverage (descriptive paired-bootstrap interval 0.449--0.485) and
0.056 in bubble retention (0.000--0.083). Both nevertheless made all three
sample calls. The reference-free frontend was faster because it retained
fewer reads and fewer callable chunks: median 160 seconds per 20x/5x library,
versus 239 seconds for the external frontend.

The 20x/0x negative result was decisive:

| Frontend | Assigned pairs | Raw called chunks | Deduplicated loci | False bubbles / callable Mb |
|---|---:|---:|---:|---:|
| External pangenome | 0.970 mean | 807 | 334 | 26.30 median (26.04--26.75) |
| Reference-free unitig | 0.556 mean | 441 | 435 | 60.13 median (58.33--61.37) |

No negative library met the three-consistent-locus sample rule, but that does
not rescue specificity: a deployable whole-genome caller cannot expose
hundreds of locally supported alternatives and rely on hidden truth windows
to choose the correct three. The likely mechanisms are repeat and paralog
cross-assignment, multi-copy paths, and recurrent error-supported edges.

At 100x/5x/1% error, the frontends continued to recover local branches but
alternate-fraction CV rose above the frozen 0.50 limit in every library.
Band-width CV remained lower than abundance CV in this condition. Thus branch
length/width and branch abundance capture different aspects of the local
graph; width alone did not correct the abundance instability.

## Frozen gate decision

The coordinate ceiling was powered (36/36 standard positive loci). Both
frontends passed standard-condition retention, 3/3 positive sample detection,
0/3 negative sample calls, abundance consistency, and the 16 GB resource
gate. Peak conservative concurrent RSS estimates were 4.81 GB externally and
4.71 GB reference-free.

Both frontends failed two mandatory criteria:

- false bubbles per callable megabase in 20x/0x libraries;
- at least one sample call in three 100x/5x/1% stress libraries.

Therefore `all_pass=false` and `expand_panel=false`. No additional strain pair
or full coverage/error matrix was run.

## Interpretation

The result refines the k-mer sphere hypothesis:

- A sequence is naturally represented as a shift walk through fixed k-mer
  states.
- A whole genome does not need to form a globally dense read cloud. An
  external minimizer scaffold or a learned global unitig index can project
  sparse reads into useful local spheres.
- Local divergence-and-rejoin evidence is necessary for strain evidence but
  is not sufficient. A single genome also contains repeat-induced local
  alternatives that satisfy the frozen fragment, continuity, and rejoin
  requirements.
- Density, abundance, and band width should be treated as separate evidence
  channels. Standard positives had consistent abundance despite variable
  branch width; high-depth/high-error libraries retained branches but lost
  abundance consistency.

The next critical experiment should not expand biological breadth. It should
add a frozen *identifiability layer* on the same held-out design: pangenome or
training-index copy-number masks, two-flank unique-marker requirements,
fragment-level error likelihoods, and a global co-abundance model that must
explain multiple independent loci with one minor fraction. Only a new,
independently frozen validation may test those changes.

## Limitations

- Reads were simulated with substitutions only; indels, chimeras, and
  platform-specific quality profiles were absent.
- Only HDE06--HDE04 was tested.
- The reference-free index used independent HDE06 training reads and should
  not be described as single-sample de novo discovery.
- Truth windows came from shared unique 31-mer anchors, which favours
  evaluable homologous loci.
- Calls outside the selected windows in positive mixtures were labelled
  off-panel, not false, because HDE06--HDE04 has real differences throughout
  the genome. False-bubble rates therefore come from the HDE06-only controls.
- With only three libraries per condition, bootstrap intervals are
  descriptive; Wilson intervals for 3/3 and 0/3 sample calls remain wide.

## Reproducible artifacts

- Frozen panel: `results/kmer_sphere_v3_panel.json`
- Development smoke result: `results/kmer_sphere_v3_quick.json`
- Full held-out result: `results/kmer_sphere_v3_heldout.json`
- Statistical summary: `results/kmer_sphere_v3_summary.json`
- Publication figure: `results/kmer_sphere_v3_summary.png` and `.pdf`
- Validation code: `kmer_sphere_v3_validation.py`
- Summary code: `summarize_kmer_sphere_v3.py`
- Tests: `test_kmer_sphere_v3.py`
