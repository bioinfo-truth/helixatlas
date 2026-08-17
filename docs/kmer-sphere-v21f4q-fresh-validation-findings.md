# V21f4q findings: prospective fresh-genome/locus validation

Issue: https://github.com/bioinfo-truth/helixatlas/issues/58

## Decision

V21f4q **failed three of its frozen conjunctive gates**, so V21g remains blocked
and the six V21b reserved-heldout genomes remain sealed.  The result is still a
substantial partial replication: complete-observable unit-macro H1 sensitivity
was 0.895 and exact-representative recovery was 0.811 across all four new genomes,
with zero reference candidates and 0.323 GiB peak RSS.

The failure is informative and localized.  Once V21f4o emitted H1, V21f4p retained
truth in 36/38 top sets (94.7%) and selected exact truth in 35/38 (92.1%).  All
seven top-set misses arose before class ranking: six truth paths were pruned from
the frozen sphere frontier, while one truth path was selected as the H0 component
and therefore excluded from the residual H1 candidate set.  The other serious
failure is specificity under coherent read-cycle artifacts: all 16 adversarial
systematic-error controls triggered H1 and one became a false unique call.

```mermaid
flowchart LR
    A[43 completely observable positives] --> B[38 V21f4o H1]
    B --> C[36 truth in V21f4p top set]
    C --> D[35 exact representatives]
    A --> E[5 empty frontiers]
    B --> F[2 truth absent from residual set]
    F --> G[1 beam pruning]
    F --> H[1 truth chosen as H0]
```

## Prospective design

The contract was committed and pushed before caller execution.  Four public
*Segatella copri* assemblies absent from V21b and V21f4n--p contributed two new
checksum-selected loci each.  Genome-by-locus was the independent unit; the 160
rows were nested technical observations:

| Sample type | Cells | Purpose |
|---|---:|---|
| Two-strain positive | 96 | Repeat copies, topology, depth, insert, quality and seed |
| Matched no-target | 32 | Ordinary stochastic-error specificity |
| Systematic cycle error | 16 | Coherent high-quality errors at fixed read cycles |
| Heterogeneous chimera | 16 | Broken within-read and mate linkage without one shared path |

The V21f4o block rule, V21f4p 0.05 likelihood-ratio set, sphere beam, simulator,
run order, thresholds, inputs, FASTA hashes and gates were frozen.  Truth and
observability were evaluation-only metadata.  The test opened none of the six
reserved V21b heldout genomes.

## Frozen gate results

| Gate | Frozen requirement | Result | Decision |
|---|---:|---:|---|
| Complete genome-locus units | at least 6 | 8/8 | pass |
| Unit-macro H1 presence | at least 0.80 | 0.895 | pass |
| Unit-macro truth in top set | at least 0.90 | 0.832 | **fail** |
| Unit-macro exact representative | at least 0.80 | 0.811 | pass |
| Minimum per-genome exact recovery | above 0 | 0.775 | pass |
| Matched no-target H1 | at most 0.02 | 1/32 = 0.031 | **fail** |
| Systematic-error false unique | 0 | 1/16 | **fail** |
| Chimera false unique | 0 | 0/16 | pass |
| Median top-set members | at most 6 | 2 | pass |
| References / determinism / RSS | 0 / yes / below 2 GiB | 0 / yes / 0.323 GiB | pass |

Because the gates were conjunctive, passing six performance/process gates cannot
override the three failures.  The V21g design authorization flag is false.

## Stage decomposition

Raw complete-observable counts explain more than the single pass/fail label:

| Stage | Success |
|---|---:|
| V21f4o H1 presence | 38/43 (88.4%) |
| Truth in V21f4p top set | 36/43 (83.7%) |
| Exact representative | 35/43 (81.4%) |
| Truth in top set, conditional on H1 | 36/38 (94.7%) |
| Exact representative, conditional on H1 | 35/38 (92.1%) |

The cell ratios are descriptive because cells are nested.  The frozen decision
used genome-locus macro rates.  Per-genome exact rates were 0.833, 0.845, 0.775
and 0.792, so the result did not collapse on one accession.

V21f4p's class-ranking mechanism therefore generalized reasonably well **when the
truth path reached the frontier**.  The fresh failure does not support further
tuning of the 20:1 top-set boundary; it redirects work to proposal completeness,
component labeling and artifact-aware presence.

## Why the seven truth paths were missed

Every miss lacked truth in the frozen residual frontier; none was a case where
V21f4p saw the truth class and ranked it outside the evidence set.

Six misses were beam-pruning failures.  Five produced an empty 128-state frontier
and one produced a one-path wrong frontier.  All six occurred in the hardest
8-copy setting; five combined interrupted topology, 0.5x depth, 220 bp fragments
and constant quality.  Four of the five empty-frontier cells contained truth
edges observed by only one physical fragment, even though every truth edge was
observed at least once.  One empty case had every truth edge supported by at least
two fragments, showing that replication alone does not explain the loss.

A read-only post-hoc diagnostic widened the beam from 128 to 1024 and the retained
frontier from 64 to 256.  It recovered truth in all six beam-attributed cases.
This is mechanistic evidence that score-only beam pruning, rather than missing
sequence information, caused those losses.  It is not a validated parameter fix:
a wider beam can increase compute and artifact candidates and must not repair the
frozen result after reveal.

The seventh miss was different.  In an 8-copy perfect-repeat, 2x, 420 bp cell, the
depth-leading H0 search selected the simulated alternate truth itself as the
`major_path`.  Residual inference then correctly searched for a second path but
excluded H0 from the identity set, making the truth label unreachable.  The sphere
contained the sequence; the output schema lost it through asymmetric H0/H1 naming.
The caller ultimately needs an unordered or abundance-labeled component set rather
than equating “path added second” with “minor strain identity.”

## What the controls revealed

### Systematic read-cycle errors

All 16 systematic-error controls produced H1.  Ten were supported only by one
fragment carrying at least three coherent differences; six also had a second
supporting fragment.  Fifteen outputs remained multi-explanation, but one had a
resolved one-member set and violated the false-unique gate.

This directly falsifies the interpretation that three linked differences on one
fragment are sufficient evidence of strain presence.  Such a fragment proves a
sequence observation, not its biological origin.  A fixed-cycle artifact can
produce exactly the evidence pattern the single-fragment escape hatch rewards.

The control is intentionally adversarial—25% of fragments receive three adjacent,
misleadingly high-quality cycle errors—so 16/16 is not an estimate of real-world
false-positive prevalence.  It is nevertheless a valid structural counterexample:
without read-cycle/orientation modeling or independent genome-coordinate
replication, the caller cannot distinguish the two explanations.

### Ordinary no-target and chimera controls

One of 32 ordinary no-targets emitted H1 (3.125%, just above the frozen 2% gate).
It remained multi-explanation and was driven by two fragments each supporting a
single event.  This exposes the complementary weak point: two stochastic errors at
one sphere edge can occasionally pass the replicated-only rule.

One of 16 heterogeneous chimeras emitted H1, supported by a single fragment, but
its seven-member top set remained multi-explanation.  Zero chimeras produced a
false unique call, so the preregistered chimera gate passed.  Recurrent identical
chimeras remain outside this test because short reads alone may make them
observationally equivalent to a genuine minor path.

## Natural-sampling boundary and efficiency

Only 43/96 positives were completely observable.  Across all positives, without
conditioning, H1 presence was 42/96 (43.8%), top-set truth 36/96 (37.5%), and exact
representative 35/96 (36.5%).  This remains an algorithmic local-path caller, not
a demonstrated low-depth end-to-end caller.

Median cell runtime was 0.086 seconds, maximum 1.24 seconds, total frozen-run time
21.4 seconds, and peak RSS 0.323 GiB.  The implementation used zero reference
candidates, so work remained tied to the observed sphere frontier rather than the
number of theoretical strains.

## Conclusions and next engineering boundary

V21f4q supports three conclusions:

1. **Block-aware class identity largely transfers.** Conditional 94.7% top-set and
   92.1% exact recovery on new genomes/loci is a real positive signal.
2. **The current frontier is incomplete in hard repeats.** Fragment-aware evidence
   arrives too late, after an edge-score beam has already discarded the true path.
3. **One coherent fragment cannot establish biological presence.** It may propose
   a path, but systematic-error controls show that presence needs cross-fragment
   genome-coordinate agreement or an explicit artifact alternative.

The next remediation should therefore keep V21f4p ranking frozen and change two
earlier interfaces:

- make proposal search fragment-block-aware and diversity-preserving, using
  bounded column generation/A* or state equivalence instead of simply widening
  the beam;
- demote single-fragment multi-event evidence to `molecule_ambiguous` unless a
  second fragment supports the same genome-coordinate block with cycle and
  orientation diversity;
- model read-cycle systematic error explicitly and strengthen single-event
  replicated calls;
- return both H0 and H1 components as a path set, then assign abundance, so a true
  path selected as H0 is not erased from identity reporting.

Those changes require a new development-only contract and new control instances.
The present validation rows must remain frozen evidence, not become a replacement
heldout.  V21g and V22 remain blocked.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4q-fresh-validation-preregistration.md`
- experiment driver: `kmer_sphere_v21f4q_fresh_validation.py`
- attribution driver: `kmer_sphere_v21f4q_fresh_validation_attribution.py`
- frozen contract: `results/kmer_sphere_v21f4q_fresh_validation_contract.json`
- prospective result: `results/kmer_sphere_v21f4q_fresh_validation.json`
- post-hoc attribution: `results/kmer_sphere_v21f4q_fresh_validation_attribution.json`
