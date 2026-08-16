# V21f4a2 preregistration: sphere-branch path decomposition

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4a2_sphere_path_decomposition_contract.json`

V21f4a showed that fragment-by-pathlet matching preserves strong source signal,
but global NMF partitions the full read matrix mainly by coordinate and coverage.
V21f4a2 tests one candidate-free remediation: use the observed single-base shift
graph itself to locate local bifurcations, project onto their path neighborhoods,
and only then decompose paired fragments.

This is a development-only representation audit. It is not the V21f4b
fragment/background caller, does not change the V21f3 or V21f4a failures, and
does not open reserved heldout.

## Frozen algorithm

Build the full binary TF-IDF fragment-by-pathlet matrix with 41-base pathlets,
minimum support two, no maximum document-frequency exclusion, and stride one.
Connect pathlet `x` to `y` only if `x[1:] == y[:-1]`, preserving orientation.
Graph construction must be O(4V+E).

Candidate-free branch seeds have directed in-degree or out-degree greater than
one. Retain all observed nodes within the frozen undirected collection radius,
but preserve original direction in the projected graph. An empty projection is
an explicit no-observed-branch result.

Fit two non-negative fragment/pathlet factors with objective
`||X-WH||^2 + lambda * Tr(H L H^T)`. Source labels, candidate paths, genome
coordinates, fragment starts, and truth are excluded from graph construction,
projection, and fitting. Factor scale is fixed by unit-L2 membership columns so
the graph penalty cannot be reduced by scale alone.

## Panel and screen

Reuse the 54 positive and 54 no-target V21f4a long-path development cells at
technical seed `2026081505`, with correct and frozen broken-link arms. The six
reserved-heldout genomes remain sealed.

The frozen grid is:

- branch radius: 5, 10, 20, 40 shifts;
- graph weight: 0, 0.1, 1.0;
- pathlet bases 41; minimum support 2; maximum fraction 1.0;
- two factors; seed 2026081605; maximum 300 graph-update iterations.

Evaluation labels are opened only after fitting. A positive cell is eligible in
an arm when each source contributes at least four projected fragments containing
a pathlet unique to one of the two known local paths. Primary metrics are
permutation-invariant balanced source accuracy, correct-minus-broken accuracy,
and distinct major/alternate factor decoding. No-target branch incidence,
projected size, and factor balance are descriptive; a graph branch or forced
second factor is never a strain call.

Selection first requires all six development genomes and at least 18 cells
eligible in both arms, then maximizes correct-minus-broken genome-macro accuracy,
correct-link accuracy, distinct-factor decoding, and finally prefers smaller
radius and lower graph weight.

## Frozen feasibility rule

The mechanism passes only if:

1. all six genomes and at least 18 matched positive cells are eligible;
2. correct-link genome-macro balanced accuracy is at least 0.75;
3. correct-minus-broken accuracy is at least +0.05;
4. distinct major/alternate factor decoding is at least 0.75;
5. correct-link accuracy improves on the locked V21f4a 0.651738 baseline by at
   least 0.05;
6. output is deterministic, all unit tests pass, and peak RSS is below 2 GiB.

A pass supports sphere-branch projection as a front end for V21f4b likelihood.
A failure retains the implementation as a diagnostic API but does not authorize
further tuning against the same outcomes.

