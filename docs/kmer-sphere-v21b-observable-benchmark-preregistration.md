# V21b preregistration: observability-conditioned path benchmark

Issue: https://github.com/bioinfo-truth/helixatlas/issues/19

Contract: `results/kmer_sphere_v21b_observable_benchmark_contract.json`

## Question and boundary

V21b separates two questions that V21 pooled: whether the reads contain every edge
needed to spell the true entrance-to-exit alternate path, and whether the caller can
recover that path when those edges are present.  Complete truth-edge observability is
evaluation metadata.  It is never supplied to candidate generation, scoring, or the
call decision.

V21b freezes the benchmark and audits the simulator; it does not select or promote a
solver.  V19 remains the production baseline and V20R remains unchanged.

## Experimental units and partitions

The source genome is the independent biological unit.  Three loci, factor cells, and
read seeds are nested technical observations.  Twelve assemblies not used by V21 are
frozen before remediation: six development genomes and six sealed reserved-heldout
genomes.  Solver issues V21c–V21f may use development genomes only.  Reserved-heldout
truth may be opened once by V21g after code, thresholds, and gates are frozen.

Each genome contributes one substitution, one tandem-repeat, and one donor-segment
local context.  Locus coordinates, transformations, input hashes, and split are fixed
in the machine-readable contract.  The common 20-mer entrance and exit lie entirely
outside every transformed interval, so both major and alternate paths are reachable
from the same supplied boundary nodes.  Donor segments are selected within split;
development loci never consume reserved-heldout donor sequence.

## Factorial design

- dominant path: 10x;
- alternate path: 0.5x, 1x, 2x, or 4x;
- per-base error probability: 0.002 or 0.01, encoded by the corresponding constant
  Phred score in this controlled benchmark;
- physical fragment-length mean: 220, 300, or 500 bp with SD 30 bp;
- two-strain and no-target controls;
- three seeded technical libraries nested within each genome/locus cell.

PE150 insert means describe the physical DNA fragment.  Fragments may be shorter
than 300 bp, producing overlapping mates.  The simulator clips only at one read
length and local-sequence length.  Every cell records requested and realized insert,
mate overlap, unsequenced mate gap, fragment count, and truth-edge observability.

Run order is deterministically randomized and blocked across split, genome, context,
depth, error, fragment geometry, sample type, and seed.  The same read multiset is
used for solver ablations wherever the comparison permits it.

## Endpoints

Co-primary algorithmic endpoint:

- exact alternate-path recovery among cells for which all true path edges occur in
  the observed read multiset, aggregated genome-macro and reported by context.

Co-primary specificity endpoint:

- false alternate reports in no-target controls, with one-base and larger deviations
  reported separately.

Secondary endpoints include natural-sampling exact recovery, observable-path rate,
correct-or-abstain outside the observable subset, pair gain over the broken-link
ablation, edit distance, candidate count, runtime, and peak RSS.

The complete-observability target for final V21g qualification is at least 80% exact
recovery overall, no-target false alternates at most 2%, non-zero per-genome recovery,
predeclared per-context floors, and a positive pairing gain in informative cells.

## Leakage and interpretation

Observability is computed after reads have been simulated, from the observed edge set
and the frozen truth path.  It may filter or stratify evaluation rows only.  It cannot
choose graph edges, paths, parameters, thresholds, or abstentions.  Natural-sampling
and observability-conditioned results remain separate: success conditional on
observability demonstrates algorithmic capability, not low-depth end-to-end recovery.

No result from the V21 heldout genomes is reused for V21b solver selection.  V21
remains an informative negative result rather than becoming development data.
