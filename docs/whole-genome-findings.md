# HelixAtlas minimal whole-genome findings

## Summary

This benchmark tested whether the local branching mechanism observed in the
synthetic pilot generalizes to natural *Segatella copri* isolates and whether
the same representation can separate isolates directly in a genome-wide
random read cloud. The experiment gives two distinct answers. Natural sequence
divergence produces strong local branches when homologous neighborhoods are
sampled densely around shared sequence anchors. In contrast, independently
sampled reads from complete genomes do not organize into isolate-specific
global clouds, and the present method does not recover 10% or 1% target
isolates from random paired-end mixtures.

The lightweight ordered representation remains the stronger local research
representation, but this experiment contradicts any interpretation of the
current prototype as a genome-wide strain caller. Its next algorithmic problem
is not vectorization speed. It is the missing mechanism that connects sparse
reads from the same genomic neighborhood or paired-end fragment.

![Whole-genome benchmark summary](../results/whole_genome_metrics.png)

## Experimental design

The panel contains three current RefSeq complete-genome assemblies. DSM 18205
is the anchor, while HDE06 and HDE04 are independently assembled natural
targets. The FASTA files were downloaded once, retained locally outside Git,
and verified against the SHA-256 values in
[`data/whole_genome_panel.tsv`](../data/whole_genome_panel.tsv).

| Isolate | RefSeq accession | Assembly | Total length | Contigs | Role |
|---|---|---|---:|---:|---|
| DSM 18205 | GCF_025151535.1 | ASM2515153v1 | 3,325,514 bp | 1 | anchor |
| HDE06 | GCF_019249655.2 | ASM1924965v2 | 4,353,831 bp | 2 | target |
| HDE04 | GCF_019249805.2 | P4E | 4,423,464 bp | 2 | target |

The experiment has a local mechanism test and an operational genome-wide test.
For the mechanism test, each anchor-target pair contributes 400 exact
canonical 31-mers that occur once in both longest contigs. Eleven 150-base
windows at offsets from -25 to +25 bases are extracted around each locus in
each isolate. The exact anchors and coordinates are used only to construct and
evaluate homologous local neighborhoods; they are not inputs to the
vectorizers.

For the operational test, paired-end 150-base reads are sampled independently
across all contigs with a mean fragment length of 350 bases and a substitution
error rate of 0.2%. A balanced panel contains 750 read pairs from each isolate,
for 4,500 reads in total. Pairwise DSM 18205–target mixtures contain 2,500
fragments, or 5,000 reads, at target fractions of 50%, 10%, and 1%. Each
abundance condition is independently simulated three times.

Both `single_k15` and `k15_plus_order16_lite` produce 8,192-dimensional sparse
read vectors followed by the same fixed 128-dimensional random projection.
Nearest-neighbor metrics use ten neighbors. Isolate labels are retained only
for evaluation and plot coloring.

## Local natural-isolate branching

Only 6.0% of HDE06 center reads and 3.75% of HDE04 center reads are identical
to the corresponding DSM 18205 read, so most anchored windows test natural
sequence divergence rather than exact duplicates. Both vectorizers resolve
the divergent local neighborhoods. The median cross-isolate distance is more
than nine times the median distance produced by a five-base shift within an
isolate.

| Target | Vectorizer | Divergent branch/local-shift ratio | Adjusted divergent-center separation | Reads/s |
|---|---|---:|---:|---:|
| HDE06 | single k=15 | 9.157 | 0.881 | 5,697 |
| HDE06 | k=15 + order-lite | **10.098** | **0.898** | 2,635 |
| HDE04 | single k=15 | 9.331 | 0.872 | 5,377 |
| HDE04 | k=15 + order-lite | **10.032** | **0.894** | 2,636 |

Relative to single k=15, order-lite increases the natural branch ratio by
10.3% for HDE06 and 7.5% for HDE04. The adjusted local separation increases by
0.017 and 0.022, respectively. This result supports the synthetic pilot's
mechanism conclusion: a small sequence-order channel strengthens local
branching. The improvement is real but modest, and it costs approximately a
2.1-fold reduction in pure-Python throughput in this benchmark.

## Genome-wide random read cloud

The same local signal does not become a global isolate partition when reads are
sampled independently across complete genomes. In the balanced three-isolate
panel, the random same-label neighbor baseline is 0.333. Single k=15 produces a
same-label fraction of 0.332 and an adjusted separation of -0.0017, while
order-lite produces 0.337 and an adjusted separation of 0.0058. Balanced
10-nearest-neighbor accuracy is 0.336 and 0.341, respectively, which is
effectively the one-third chance level.

The Uniform Manifold Approximation and Projection visualization agrees with
the quantitative result: the three isolate labels remain intermixed for both
representations. Mate linkage is also absent. Only 0.27% of reads have their
paired-end mate among their ten nearest neighbors.

![Balanced whole-genome UMAP](../results/whole_genome_umap.png)

## Abundance sweep

Adjusted target separation remains close to zero at every tested abundance.
Values below are means and sample standard deviations over three independent
read simulations. A value of zero means that target reads have no more
same-target neighbors than expected from the mixture fraction.

| Target | Fraction | single k=15 | k=15 + order-lite |
|---|---:|---:|---:|
| HDE06 | 50% | 0.0202 ± 0.0030 | 0.0193 ± 0.0041 |
| HDE06 | 10% | 0.0054 ± 0.0008 | 0.0045 ± 0.0031 |
| HDE06 | 1% | 0.0007 ± 0.0082 | 0.0054 ± 0.0095 |
| HDE04 | 50% | 0.0042 ± 0.0142 | 0.0169 ± 0.0104 |
| HDE04 | 10% | 0.0153 ± 0.0039 | 0.0042 ± 0.0051 |
| HDE04 | 1% | 0.0007 ± 0.0023 | 0.0020 ± 0.0020 |

At 50% abundance, target 10-nearest-neighbor recall ranges from 0.381 to
0.402, below the 0.5 random-mixture fraction. At 10% and 1%, mean target recall
is zero or at most 0.0007. The current per-read embedding therefore provides
no useful low-abundance isolate detection in a genome-wide random mixture.

## Interpretation and limits

The local and global results are not contradictory. Densely sampled homologous
windows create local continuity, allowing sequence differences to form two
nearby branches. Sparse random reads do not reveal which distant points belong
to the same genomic neighborhood, and the current ordered-pair channel encodes
order only within one read. It does not encode paired-end linkage, coverage
continuity, or a longer-range assembly graph.

This is still a small simulation study. It uses three assemblies from one
species, two anchor-target comparisons, 400 exact shared loci per comparison,
substitution errors without indel or quality-profile errors, and three
simulation replicates per abundance. The exact anchors are an evaluation
device rather than a discovery method. Replicate simulations measure read
sampling variability, not biological population variability. Consequently,
the strong anchored result should be interpreted as mechanism evidence, not
as strain-calling performance.

The next experiment should introduce an explicit read-linkage or local
aggregation stage before further low-level optimization. Candidate mechanisms
include paired-end joint vectors, mutual-nearest-neighbor graphs, and
coverage-supported local read communities. A successful extension must
preserve the anchored branch signal while lifting genome-wide adjusted
separation materially above zero at 10% abundance on held-out isolates.

## Reproduction

Run the following commands from the repository root:

```bash
uv sync
scripts/download_whole_genome_panel.sh
uv run python -m unittest
uv run python whole_genome_benchmark.py
```

The complete machine-readable result is
[`results/whole_genome_benchmark.json`](../results/whole_genome_benchmark.json).
The fixed random seed is 20260730, and the measured end-to-end runtime on the
recorded eight-core Apple M1 environment was 109.4 seconds.
