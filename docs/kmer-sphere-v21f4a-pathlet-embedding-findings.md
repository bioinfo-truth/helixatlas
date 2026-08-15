# V21f4a findings: decodable fragment-by-pathlet embedding

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4a **fails its frozen representation feasibility rule**, but cleanly
separates a successful representation from an unsuccessful unsupervised readout.
The sparse pathlet matrix contains strong strain-path information and makes
paired linkage useful.  A global two-factor NMF does not reliably assemble that
information into two strain factors; it frequently partitions reads by genomic
location or coverage instead.

Reserved-heldout outcomes remained sealed.  This result does not alter the
V21f3 failure and does not authorize V21g or a production strain call.

## Frozen primary result

The selected configuration was `p61_s3_f0.50`: 61-base pathlets, at least three
unique supporting fragments, and exclusion of pathlets present in more than 50%
of a cell's fragments.  Selection used the frozen ordering and all 18 grid
configurations are retained in the development artifact.

| Endpoint | Result | Frozen gate | Pass |
|---|---:|---:|:---:|
| Matched eligible cells / genomes | 29 / 6 | >=18 / 6 | yes |
| Correct-link balanced source accuracy | 65.2% | >=75% | **no** |
| Broken-link balanced source accuracy | 58.7% | descriptive | — |
| Correct-minus-broken accuracy | +6.4 pp | >=+5 pp | yes |
| Distinct major/alternate factor decoding | 37.9% | >=75% | **no** |
| Worst context pairing delta | +0.6 pp | >=0 pp | yes |
| Deterministic | yes | required | yes |
| Peak RSS | 0.327 GiB | <2 GiB | yes |

All six genomes contributed.  Twenty-nine of 54 positive cells were eligible in
both correct and broken arms; the remaining cells lacked four replicated,
source-informative embedded fragments from each source under the selected strict
support filter.  This is an explicit observability boundary, not an abstention
that can be counted as a negative.

## The useful signal is in candidate-to-fragment pathlet matching

The preregistered mechanistic secondary endpoint queries the fitted sparse space
with the known major and alternate paths after representation construction.  It
does not use those paths or source labels to build the matrix.

| Readout | Correct pairs | Broken pairs | Pairing delta |
|---|---:|---:|---:|
| Global two-factor NMF | 65.2% | 58.7% | +6.4 pp |
| Direct path-to-fragment similarity | **98.2%** | 74.5% | **+23.6 pp** |

Direct pathlet matching was consistently strong by biological context:
substitution 98.4%, tandem repeat 99.4%, and donor segment 97.3%.  It also held
for abutting and narrow-gapped geometry at 99.5% each.  Wide-gapped fragments
were harder but remained at 92.0%.  Breaking mate associations reduced every
context by 21.8--25.8 points and every geometry by 15.9--29.1 points.

This validates three implementation claims:

1. a paired fragment can be represented as one sparse row without losing the
   path identity carried by its two mates;
2. replicated pathlets suppress isolated sequencing-error features while
   retaining source-discriminating local walks; and
3. multiple linked pathlets provide a large, directionally correct constraint
   when the same candidate paths are compared on the same fragment set.

It does **not** show 98.2% caller accuracy.  The two source paths are known
evaluation queries, the cells are synthetic development data at 4x alternate
depth, and the analysis is restricted to branch-informative fragments.  A real
caller must generate candidates, score every candidate against the same eligible
fragments, include a background/non-mapping state, and calibrate no-target
reporting.

## Why global NMF failed

Only 37.9% of eligible cells assigned the known major and alternate paths to
different factors.  The failure is not repaired by a nearby grid point: across
the frozen grid, correct-link source accuracy ranged only from 61.0% to 65.6%,
and distinct-factor decoding from 13.9% to 50.4%.

The no-target control is especially diagnostic.  Although every no-target cell
contains only major-source reads, forced two-factor NMF allocated an average
46.6% of factor mass to the smaller factor.  Therefore factor balance is mainly
capturing coordinate/coverage structure and cannot be interpreted as minor
strain abundance.  A read embedding can contain accurate local path evidence
without its global low-rank axes corresponding one-to-one with biological
strains.

Longer pathlets improved the best unsupervised separation, and the strict 50%
backbone filter increased pairing contrast.  Those trends support local branch
focus, but tuning NMF further would optimize the wrong endpoint.

## Decision and next implementation

Do not use factor count or NMF membership as strain evidence.  Preserve the
pathlet matrix and move to V21f4b, a candidate-comparative but
candidate-**fair** likelihood:

1. define the eligible fragment set from observed branch neighborhoods before
   scoring any candidate;
2. score every candidate on every eligible fragment using pathlet agreement,
   mate orientation, insert distribution, and base quality;
3. assign incompatible or unmapped evidence to an explicit background/error
   component rather than contributing zero;
4. add a parallel major-path basin specifically for gapped tandem repeats;
5. calibrate the resulting likelihood ratio against no-target cells as a
   function of path length, branching, and candidate multiplicity.

The direct 98.2% development diagnostic makes this route substantially more
promising than another unconstrained embedding or NMF sweep.  V21f4b must be
separately frozen before its development outcomes are generated.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4a-pathlet-embedding-preregistration.md`
- frozen contract: `results/kmer_sphere_v21f4a_pathlet_embedding_contract.json`
- complete grid rows and summaries:
  `results/kmer_sphere_v21f4a_pathlet_embedding_development.json`
- V21f3 attribution audit:
  `docs/kmer-sphere-v21f3-positive-attribution-audit.md`

