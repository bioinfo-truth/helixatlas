# V21f4o findings: fragment-level residual path blocks

Issue: https://github.com/bioinfo-truth/helixatlas/issues/54

## Outcome

V21f4o passed its frozen mechanism pilot and targeted development-expansion
gates. On the 39 completely observable V21f4n development positives, H1 presence
rose from 29/39 to 38/39. All 29 previous H1 calls were retained, 9/10 previous
presence failures were rescued, and all 32 development no-target cells remained
non-H1. The four-cell pilot separately achieved its exact frozen boundary of 3/4
rescues and 0/4 matched no-target H1 calls.

This is a development remediation pass, not a production qualification or a new
independent accuracy estimate. The ten rescue cells were selected precisely
because their old outcomes were known, and the previously examined internal-
validation block cannot be relabeled as blind. Reserved heldout genomes remained
sealed and V21g remains unauthorized.

```mermaid
flowchart LR
    A[V21f4n: 39 fully observable] --> B[29 old H1]
    A --> C[10 old H0 / non-identifiable]
    C --> D[9 rescued by path blocks]
    C --> E[1 still no sphere frontier]
    B --> F[29/29 retained]
    D --> G[38/39 total H1]
    F --> G
    G --> H[32/38 old denoiser truth class top]
    H --> I[25/38 exact top representative]
```

## Frozen results

| Stage | Positive/rescue H1 | Prior H1 retained | No-target H1 | Result |
|---|---:|---:|---:|---|
| Four-cell mechanism pilot | 3/4 | not evaluated | 0/4 | pass |
| Development expansion | 9/10 | 29/29 | 0/32 | pass |

All deterministic process controls passed:

- one fragment with one candidate-specific event was rejected;
- one fragment with three coherent events was retained;
- two distinct fragments supporting one event were retained;
- two byte-identical records produced `molecule_identity_ambiguous`, not H1.

Inference used zero reference strain candidates. Peak RSS was 0.302 GiB, below
the frozen 2-GiB ceiling.

## What changed algorithmically

The old presence layer rewarded or penalized candidate-specific k-mer edges one
at a time and required replicated edge support. This is conservative but treats a
single physical read carrying a long coherent alternate block as if it contained
many unrelated singleton edges.

V21f4o instead evaluates one complete observed sphere path at the physical-
fragment level:

1. compare the path with the depth-leading major path and group nearby base
   changes into specific path blocks;
2. quality-align each original mate to the same inferred flanks under H0 and H1;
3. fit a fixed major/alternate mixture over physical-fragment log evidence;
4. count a fragment once, irrespective of how many overlapping k-mers it emits;
5. accept a single fragment only if it carries at least three distinct coherent
   candidate events, otherwise require at least two independent fragments;
6. pay a description-length cost for every disconnected block;
7. decide from the exact-duplicate-collapsed molecule lower bound.

The candidate paths still come from the bounded observed k-mer sphere frontier.
The computation therefore depends on observed paths and anomalous fragments, not
on the theoretical number of reference strains.

## Main attribution: coherent fragments, not mostly multiple pairs

The data determined which evidence mode was available:

| Evidence mode among nine rescues | Cells |
|---|---:|
| One fragment carrying a coherent multi-event block | 8 |
| At least two candidate-specific fragments | 1 |

The eight single-fragment rescues contained 10--39 supported candidate-specific
base events in their leading path. These are not 10--39 independent k-mer votes;
they are distinct base observations within one molecular path block, evaluated
jointly against the probability that the major path produced all of them as
sequencing errors.

Only one rescue cell had two candidate-specific physical fragments. Multi-pair
constraints remain implemented and useful, but this panel cannot demonstrate
that they are the dominant rescue mechanism because most low-abundance cells
simply did not sample two alternate molecules. Claiming a multi-pair mechanism
from these results would be pseudoreplication of k-mers within a single read.

## Separation from no-target errors

| Quantity | Rescued H1 | Development no-target |
|---|---:|---:|
| Minimum / maximum net gain | 64.37 / 313.81 | -6.50 / 6.08 |
| Median net gain | 133.92 | -1.76 |
| Maximum events in leading fragment | 10--39 | 2 |
| H1 reports | 9/10 rescue set | 0/32 |

Some no-target error paths achieved a positive likelihood-minus-complexity score,
up to 6.08, but none carried the frozen three-event coherent block or independent
fragment replication. The event-structure gate, rather than a post-hoc score
threshold, prevented those paths from becoming H1.

This separation is promising but simulator-specific. Empirical systematic errors,
chimeras, index hopping, and correlated damage can create multi-base artifacts;
fresh validation must include such controls before the three-event rule can be
treated as calibrated.

## Presence improved; identity is now the bottleneck

The post-hoc audit passed the newly admitted frontiers through the unchanged
V21f4m/V21f4n denoising layer:

| Endpoint among 39 complete development cells | V21f4n | V21f4o presence + old denoiser |
|---|---:|---:|
| H1 presence | 29/39 (74.4%) | 38/39 (97.4%) |
| Truth class ranked first | 27/39 (69.2%) | 32/39 (82.1%) |
| Exact truth as top representative | 25/39 (64.1%) | 25/39 (64.1%) |

Within the nine rescues, truth was present in the frontier and in some denoised
class in 9/9, but the old denoised truth class ranked first in only 5/9 and exact
truth was the top representative in 0/9. In contrast, the 29 retained cells
exactly reproduced the old 27 truth-class-top and 25 exact-top outcomes.

This is a cross-layer mismatch, not a loss of truth sequence. Presence now
recognizes that several events on one fragment form one coherent block, but the
old denoiser immediately decomposes that block back into singleton per-event
votes. It can therefore collapse the supported path toward its depth-leading
center or choose a non-truth representative even though the complete truth path
remains in the equivalence class.

The next improvement should propagate fragment-block evidence into class
formation and representative selection. A class should aggregate the likelihood
of whole linked event sets and select a block-supported representative, rather
than independently rejecting every event that lacks a second molecule.

## The remaining presence failure

The only unrecovered cell is
`GCF_009493705.1_v21f4n_1`, copies 8, perfect repeat, 2x, insert 220, cycle
quality, seed 2026081806. The old bounded corridor returned no distinct residual
path, so V21f4o received an empty frontier and correctly abstained. Its truth
edges were individually observable, but the proposal beam did not assemble them
into a complete alternative.

This failure belongs to sphere path proposal, not block scoring. Fixing it requires
a fragment-union-aware beam state or column generation that rewards a fragment
once when it contributes a connected block. It should remain separate from the
class-ranking work so the effects are attributable.

## Molecule-identity boundary

Byte-identical reads still cannot be classified from FASTQ alone as PCR/optical
duplicates versus independently sampled molecules. V21f4o computes:

- a conservative lower bound after exact duplicate-family collapse;
- an independence upper bound over all records.

Only the lower bound can emit H1. An upper-only result is explicitly
`molecule_identity_ambiguous`. Production inputs should provide UMI or physical
start/end metadata when available rather than relying on sequence equality.

## Decision

V21f4o authorizes a separately frozen development experiment to integrate
fragment-block evidence into denoised class ranking. Although the presence result
also permits designing fresh validation, doing that immediately would validate a
caller whose exact identity rate did not improve. The higher-value next step is:

1. keep the frozen V21f4o H0/H1 decision unchanged;
2. aggregate candidate likelihood at the denoised-class level;
3. preserve linked event sets from one fragment during denoising;
4. choose a representative by class-level block likelihood while retaining
   multi-explanation output when strings remain indistinguishable;
5. verify first on the nine rescued development cells and all 32 no-targets;
6. only then freeze new loci for genuinely fresh internal validation.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4o-residual-path-blocks-preregistration.md`
- implementation: `helixatlas_path/residual_blocks.py`
- experiment driver: `kmer_sphere_v21f4o_residual_path_blocks.py`
- post-hoc audit: `kmer_sphere_v21f4o_residual_path_blocks_attribution.py`
- frozen contract: `results/kmer_sphere_v21f4o_residual_path_blocks_contract.json`
- pilot result: `results/kmer_sphere_v21f4o_residual_path_blocks_pilot.json`
- development result: `results/kmer_sphere_v21f4o_residual_path_blocks_development.json`
- attribution result: `results/kmer_sphere_v21f4o_residual_path_blocks_attribution.json`
