# V21t raw-read ordered local path-cover findings

## Decision

V21t passes its revealed-development engineering contract and is ready to be
published as a shadow adapter. It does not change the production caller and it
does not constitute independent qualification.

The central failure is repaired: a local alternate event no longer requires
one read to contain both major-compatible boundaries. Coordinate-lifted partial
read walks can now form one concrete local cover through exact overlap or one
k-mer-sphere shift. The adapter uses neither a strain candidate list nor a
minimum read count, and truth remains outside construction.

## Primary results

| Gate | Result | Required | Status |
|---|---:|---:|---:|
| Substitution truth retained | 6/6 | 6/6 | pass |
| Fully truth-edge-observable truth retained | 10/10 | 10/10 | pass |
| Matched-major-only frozen truth retained | 0/18 | 0/18 | pass |
| Maximum quotient path-cover states | 19 | <=64 | pass |
| Maximum K=8 separator entries | 256 | <=512 | pass |
| Maximum cell runtime | 0.0157 s | <=0.25 s | pass |
| Peak RSS | 0.332 GiB | <=2 GiB | pass |

All ten observable truths were constructed specifically as
`multi_read_ordered_path_cover`; none depended on the old single-read bounded
event rule.

| Context | Truth retained | Fully observable | Interpretation |
|---|---:|---:|---|
| Substitution | 6/6 | 6 | all observable truths retained |
| Donor segment | 1/6 | 1 | the other five lack at least one raw truth edge |
| Tandem repeat | 3/6 | 3 | the other three lack at least one raw truth edge |
| Total | 10/18 | 10 | **10/10 in the observable stratum** |

The apparent `10/18` breadth is therefore not eight new candidate deletions.
V21r independently recorded incomplete truth-edge observation for exactly those
eight cells. V21t does not invent an unobserved concrete sequence to make that
number look better; those observations remain partial/residual equivalence.

## Concrete repaired case

`GCF_000195955.2 / substitution / gapped_narrow / 2026082103` contains a
30-base alternate tract. With `k=20`, the affected local k-mer interval is
approximately node 146 through 194, bounded by major-compatible nodes 145 and
195. Four alternate reads touch the event, but no single read contains both
boundaries. The old adapter emitted only one-sided residuals and omitted the
truth hypothesis.

V21t instead represents the evidence as ordered pathlets:

```text
left read:   A=145 -> alternate prefix -> ... -> 151
                                           |
sphere:                                151 -> 152
                                           |
right read:                              152 -> ... -> alternate suffix -> C=195
```

The `151 -> 152` transition is either an observed coordinate overlap or the
unique one-shift sphere edge implied by the two adjacent k-mers. The quotient
cover is the concrete local `A -> ... -> C` walk, with all contributing read and
placement provenance retained. This cell now retains the truth in local Top-K.

## Representation and inference

For every oriented read and every anchor-licensed coordinate interpretation,
V21t emits:

1. one read-placement equivalence variable;
2. zero or more coordinate-lifted partial pathlets;
3. per-pathlet left/right major-anchor status, sequence quality and provenance;
4. a local ordered cover only when lifted walks agree structurally;
5. sparse read-placement-to-event relations, allowing one placement to support
   more than one compatible full alternative without duplicating the read.

Cover exploration begins at a major-compatible left boundary, extends only
forward, and stops at the first compatible right reconvergence. States with the
same lifted interval and concrete sphere walk are quotient-compressed; source
read sets are unioned as provenance instead of enumerated as subsets. Complete
paths from independent resolution blocks are never multiplied into a global
strain hypothesis.

The exact V21s oracle also received a semantics-preserving implementation fix.
Sparse relation weights and logical-conflict pairs are indexed once rather than
rebuilt for every assignment. Raw-read inconsistency-cause states that have no
state opinion or coupling are analytically integrated out: their six-state sum
is a constant and therefore cannot change any path posterior. The formerly
greater-than-90-second small quality fixture now completes in about 0.03 seconds.

## Matched no-target safety

The matched-major-only replay retains the frozen alternate truth in zero of 18
cells. One cell still contains a multi-read soft cover unrelated to the frozen
truth. That is expected and important: candidate-free representation must not
delete every sequencing-error or repeat interpretation merely because the
sample is labeled no-target. Presence calling requires later joint evidence and
calibration; V21t only guarantees that the known alternate truth is not
spuriously reconstructed in this matched shadow.

The deterministic fixtures additionally show that:

- incompatible partial walks do not form the truth cover;
- major-compatible best placements do not support a non-major event, even when
  lower-weight repeat-coordinate alternatives remain;
- overlap and direct sphere-shift joins both work;
- pair input order leaves the complete graph exactly unchanged;
- a read without an anchor remains explicitly unplaced.

## Limits and roadmap meaning

This replay used one already revealed technical seed and geometry. It proves an
implementation mechanism, not population sensitivity. It also does not solve
missing raw truth edges, denoise competing covers, apply paired-link/insert-size
opinions, infer a strain mixture, or emit a production presence call.

The important roadmap advance is earlier: the raw-read adapter can now express
the complete observable local truth before scoring. The next issue should add
late-bound paired-link opinions to these already formed local equivalence
classes and test whether they improve relative ranking without creating path
candidates or making plugin order observable. A later genome-disjoint replay is
required before any production-caller promotion.

## Reproduction

```bash
.venv/bin/python kmer_sphere_v21t_raw_read_local_path_cover.py --prepare-contract
.venv/bin/python kmer_sphere_v21t_raw_read_local_path_cover.py
.venv/bin/python -m unittest discover -s tests \
  -p 'test_kmer_sphere_v21t_raw_read_local_path_cover.py' -v
```

Machine-readable rows and all gate outcomes are stored in
`results/kmer_sphere_v21t_raw_read_local_path_cover.json`.
