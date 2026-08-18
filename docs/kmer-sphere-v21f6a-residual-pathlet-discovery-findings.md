# V21f6a candidate-free residual pathlet discovery

Issue: [#92](https://github.com/bioinfo-truth/helixatlas/issues/92)

## Result

V21f6a passed its revealed development mechanism test. It recovered both known
V21f5b wide-insert, presence-observable H0 misses as truth-compatible
conditional path languages. None of the 24 no-target, systematic-error, or
chimera controls emitted a pathlet plugin, and no partial pathlet was reported
as a unique strain identity.

This is evidence that the sphere can recover useful local sequence constraints
before a complete entrance-to-exit path exists. It is not a fresh sensitivity
or specificity estimate: the two primary misses were chosen after their prior
outcomes were known, and V21g remains sealed.

| prior H0 miss | recovered pathlet | distinct non-major events | independent fragments | largest 3-cycle fraction | result |
| --- | ---: | ---: | ---: | ---: | --- |
| `GCF_026015485.1_v21f5b_1`, seed 2026090101 | 45 bp, positions 63–107 | 21 | 2 | 0.143 | truth-compatible conditional H1 |
| `GCF_026015485.1_v21f5b_2`, seed 2026090102 | 35 bp, positions 22–56 | 10 | 2 | 0.250 | truth-compatible conditional H1 |

The wider secondary audit found a plugin in 6/14 other wide-linkage cells. All
six discoveries were truth-compatible; together with the two primary cells,
8/16 wide-linkage cells produced a discovery. Singleton-sensitive cells were
not the target of this mechanism. These secondary outcomes are descriptive
because the panel and thresholds were already revealed.

## What changed

The old proposal path required a complete sphere walk from the entrance anchor
to the exit anchor. Missing even one unobserved internal edge could therefore
turn a locally strong alternate signal into H0. V21f6a changes the inference
order:

```mermaid
flowchart LR
    R[opaque paired reads] --> D[collapse exact duplicate families]
    D --> G[pair-aware placement on observed major context]
    G --> S[subtract major-explained k-mers]
    S --> P[assemble coordinate-consistent replicated pathlets]
    P --> A{at least 3 base events<br/>and not cycle-concentrated?}
    A -- no --> H0[leave language unchanged]
    A -- yes --> C[paired-pathlet constraint plugin]
    C --> L[conditional PathLanguage]
    L --> F[future filters: more pairs, reference, long reads]
```

The reusable implementation is in `helixatlas_path/residual_pathlets.py`.
It consumes no candidate strain sequences. The major context is used only as
the already-observed dense path and coordinate scaffold. Exact non-major 21-mer
chains must recur at the same coordinate in at least two duplicate-collapsed
molecules. The chain must contain at least three actual base differences from
the major and less than half of its event support may fit one three-cycle raw
read window.

Each surviving chain becomes one `PairedPathletConstraintPlugin`. If mutually
incompatible chains are found, they are returned as separate language branches;
they are not ranked early or incorrectly intersected. A 35–45 bp pathlet fixes
only those positions. Every other position stays unresolved, so the caller
reports `h1_conditional_path`, never a unique strain.

## Why the controls matter

Three of 24 controls did contain coordinate-replicated novel 21-mers. This is a
useful warning: “the same novel edge appeared twice” is still not enough to
prove a strain. After overlapping k-mers were collapsed to their driving base
events, every control chain reduced to a single abnormal base and was rejected
by the three-event boundary. The matched chimera controls contributed no
eligible target-interval chain.

The positive chains behaved differently. Their 10 and 21 non-major bases were
spread across the local path and across raw read cycles. They therefore require
a coherent alternate pathlet as a much smaller explanation than independent
base errors. This directly implements the principle that the smallest model
explaining all evidence should drive the call, without a permutation null or a
catalog-sized candidate comparison.

## Safety and reproducibility

- All 56 V21f5b read multisets replayed exactly.
- Reversing input order produced identical audits and plugins in every cell.
- Plugin application was idempotent in every cell.
- Exact duplicate read-pair families contributed one molecule.
- Reference candidate count was zero.
- Control plugins and control unique identities were both 0/24.
- All eight discovered wide-linkage languages were truth-compatible.
- V21g reserved heldout accessions were not opened.

The focused unit tests additionally exercise a replicated multi-event pathlet,
a duplicated one-base error, a same-cycle three-base artifact, exact duplicate
families, deterministic discovery, and idempotent language application.

## Interpretation and boundary

The key advance is not merely a higher score. It is a corrected state model:
the direct output is now a constrained path equivalence class, and the evidence
discovery stage is a plugin that narrows that class. Complete de novo assembly
is no longer a prerequisite for using observed local sequence.

Important limitations remain:

1. Coordinate placement currently uses a fixed-length observed major context;
   indel-length path languages are not represented.
2. Multiple separated pathlets are emitted conservatively as separate branches;
   a later joint fragment-cover filter should decide which can coexist.
3. Two selected positives cannot establish a production threshold. The
   three-event and cycle-concentration cutoffs require prospective confirmation.
4. A discovered pathlet is evidence for an alternate local branch, not by
   itself a named strain. Strain or mixture resolution must come from subsequent
   filters and convergence of the language.

## Recommended next boundary

V21f6b should freeze the implementation unchanged and run fresh technical seeds
on unselected development loci, with matched no-target, systematic-cycle, and
chimera controls. The primary endpoints should be observable-subset conditional
H1 recovery, truth containment rather than exact completion, zero control
plugins, and calibration of pathlet coexistence across multiple paired
fragments. Only after that prospective boundary passes should this discovery
plugin be wired into the production caller or V21g be considered.

Reproduce with:

```bash
uv run python -m unittest tests.test_residual_pathlets tests.test_path_language
uv run python kmer_sphere_v21f6a_residual_pathlet_discovery.py
```

Machine-readable results are in
`results/kmer_sphere_v21f6a_residual_pathlet_discovery.json`.
