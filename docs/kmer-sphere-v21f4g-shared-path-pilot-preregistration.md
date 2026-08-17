# V21f4g preregistration: three-case shared sphere-path pilot

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4g_shared_path_pilot_contract_v3.json`

Amendment (2026-08-17): the first frozen contract omitted the structural
requirement that the truth must be an alternate candidate rather than candidate
zero. Its first execution stopped with `StopIteration` before writing an outcome
file. The donor/gapped-wide `GCF_019249765.2` truth occupied candidate zero and
could not test the stated mechanism. Contract v2 adds `truth candidate index > 0`
and applies the same lexicographic-unused-genome rule, selecting
`GCF_051861795.1` (truth index 10). The original contract is retained unchanged as
an audit record; no V21f4g scientific outcome was observed before this amendment.

Analysis clarification (2026-08-17): contract v2 execution also stopped before
writing an outcome because a structurally abstaining V21f4f comparison returned
no truth rank. Contract v3 defines an unranked baseline truth as `number of scored
alternates + 1`, the conventional rank immediately after the candidate list. The
V21f4g shared-path ranks, cases, gates and score formula are unchanged; v2 is
retained as a second audit record.

V21f4f showed that replicated candidate-relative linkage distinguishes correct
from broken pair association, but does not identify the correct sequence. V21f4g
therefore tests one narrower mechanism before any panel-wide work: can multiple
paired fragments form one physically connected support chain on the same bounded
sphere walk?

This is a debugging pilot, not a performance estimate. The source genome remains
the independent biological unit, but three deliberately heterogeneous cases are
too few for population claims.

## Frozen stage-A cases

Select one already candidate-complete V21f4f positive from each predeclared
context/geometry block, using the lexicographically first unused development
genome, then add the matched no-target cell:

| Context | Geometry | Accession |
|---|---|---|
| substitution | abutting | GCF_009493705.1 |
| tandem_repeat | gapped_narrow | GCF_026015265.1 |
| donor_segment | gapped_wide | GCF_051861795.1 |

The exact six cell IDs are stored in the frozen contract. Selection uses V21f4f
eligibility, truth candidate index greater than zero and structural strata, not
V21f4g scores or ranks. Candidate sequences
and the common observed flanks are generated once from each cell's original pairs
and reused across correct and broken arms. Reserved heldout remains sealed.

## Fixed mechanism

Candidate zero from the bounded generator is the truth-blind depth-leading major
path. Every alternate candidate is one connected sphere walk. Map each deduplicated
paired fragment jointly to the candidate with the V21f4e FR, quality and insert
model, and retain it only when:

1. both mates have a compatible joint placement within three insert SDs;
2. at least one observed 21-mer belongs to a candidate-specific block relative to
   the major path.

Represent each retained fragment by its physical interval on the candidate. Merge
overlapping intervals into components and score only the largest connected
component using the frozen combination of normalized specific-block support,
independent fragment count, two-sided support, span and conditional linkage. Use
the same 120-base common flanks and insert parameters as V21f4f. There is no grid
and no threshold fitting.

For comparison only, recompute each truth's V21f4f selected rank (relative weight
0.5, support 2, log-Bayes threshold-independent ranking) on the same cases. If
V21f4f structurally abstains before ranking the truth, assign rank `number of
scored alternates + 1`.

## Positive-signal and stopping rule

Stage A is positive only if every condition holds:

1. all three positive truths remain in the frozen candidate dictionary;
2. correct-arm truth ranks in the top three for at least 2/3 cases;
3. correct association gives a better truth rank, or the same rank with a higher
   truth-chain score, than broken association in at least 2/3 cases;
4. correct truth rank is no worse than V21f4f in at least 2/3 cases and strictly
   improves in at least one;
5. the correct truth chain contains at least two independent fragments in at
   least 2/3 cases;
6. the correct truth score exceeds its matched no-target maximum in at least 2/3
   blocks, and no no-target candidate has both a replicated specific block and a
   two-fragment connected chain;
7. candidate-fragment accounting, deterministic replay and RSS below 2 GiB pass.

If any gate fails, stop without testing more development cells and report the
mechanistic cause. If all gates pass, stop and authorize a separately frozen
stage-B diversity screen; do not automatically open the remaining development
panel or heldout.
