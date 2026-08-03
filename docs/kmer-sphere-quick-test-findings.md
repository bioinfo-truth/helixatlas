# K-mer sphere quick-test findings

## Conclusion

The k-mer sphere hypothesis is valid as a fixed sequence-state model and
promising as the substrate for local strain evidence. It is not useful as an
unweighted global similarity graph by itself. Every sequence can be represented
exactly as a walk through fixed k-mer nodes connected by one-base shifts, but
biological structure appears only after the graph is weighted and restricted
to trajectories actually traversed by reads.

The quick test therefore supports a specific implementation direction:
construct an implicit universal node space, accumulate sample-specific node and
edge traversal counts, suppress unsupported error edges, compact supported
chains into unitigs, and detect repeated local paths that diverge and rejoin.
It does not support embedding the complete unweighted universal graph and using
its shortest-path distance as a biological metric.

## Universal graph and complete-genome walk

The explicitly constructed k = 4 universal graph contained the expected 256
nodes and 1,024 directed edges. Every node had four incoming and four outgoing
edges, the graph was strongly connected, and its directed diameter was four.
The small diameter is a useful negative result: any k-mer can be transformed
into any other k-mer in at most k appended bases. Consequently, an unweighted
diffusion or shortest-path embedding of the complete graph would make unrelated
k-mers artificially close.

The longest HDE06 contig was then streamed through the implicit k = 21 graph.
Its 4,260,683 bases produced 4,260,663 k-mer states and 4,260,662 consecutive
transitions. Every transition exactly matched the bitwise one-base shift rule;
there were no violations. This confirms the central construction without
materializing the \(4^{21}\) universal nodes.

## Dense local paths versus ungrouped whole-genome reads

Fifty shared unique HDE06–HDE04 anchors produced 1,100 densely tiled reads.
Every read shared at least one k = 21 node and at least one ordered shift edge
with another read. For both node-overlap and edge-overlap retrieval, the top
neighbor came from the correct genomic locus for 1,100 of 1,100 reads. The top
neighbor had the same isolate label for only 76.5% of reads, which is expected:
the fixed sphere organizes reads primarily by homologous locus, not by global
strain identity.

The same representation behaved very differently on 1,500 randomly sampled,
unpartitioned reads from DSM 18205, HDE06, and HDE04. With k = 21, only 63 reads
(4.2%) shared any k-mer node with another read, and only 59 reads (3.9%) shared
an ordered edge. Among the linked subset, same-strain top-neighbor fractions
were 58.7% and 59.3%, but this corresponded to only 2.5% and 2.3% of all reads.
Only 0.13% of read pairs placed their two mates in the same observed component.

Reducing k to 15 increased node linkage to 11.6%, but introduced more
cross-strain connections. Node-overlap same-strain purity among linked reads
was 40.2%. Requiring an ordered edge reduced linkage to 7.5% and increased
conditional same-strain purity to 49.1%. Thus ordered transitions improve
specificity at the cost of linkability, but neither k solves sparse
whole-genome connectivity without additional coverage or a template.

These results explain the earlier UMAP cloud. A fixed sphere gives all reads a
common coordinate system, but two non-overlapping reads still have no observed
path between them. This is appropriate behavior rather than a failure of the
state model.

## Traversal density

The coverage sweep quantified when an observed trajectory becomes recoverable.
At 0.2% sequencing error, raw k = 21 edges recovered 56.6% of true interval
edges at 1× coverage, 80.2% at 2×, 97.4% at 5×, and 99.8% at 10×. Raw graph
recall was high at the upper coverages, but the false-edge fraction rose from
6.6% at 1× to 16.0% at 5× and 26.6% at 10× because each sequencing error
created a run of unique erroneous transitions.

Requiring an edge to appear at least twice removed nearly all error edges. At
5×, supported-edge recall was 91.0% with a false-edge fraction of 0.08%. At
10×, recall was 99.55% and no false supported edge occurred in the three
replicates. This is the expected density effect: repeated traversal separates
a genomic band from isolated sequencing-error paths.

High total edge recall did not guarantee a single unbroken path. At 5× and
minimum support two, the longest continuous recovered reference segment
covered only 8.7% of the 20 kb interval. At 10× it covered 46.2%, despite
99.55% aggregate edge recall. Small coverage gaps therefore fragment a nearly
complete graph. Unitig compaction must be paired with bounded gap bridging,
paired-end constraints, or a pangenome/template path rather than assuming that
high edge recall implies global continuity.

## Local bubble control

The synthetic strain control used a 2 kb major sequence and a minor sequence
with a 30 bp substituted tract. At 20× total coverage and 5× minor coverage,
all three libraries contained a supported rejoining bubble. The alternate
paths had seven or eight independent fragments, continuity of 1.0, and
two-sided rejoin evidence. None of the three 20× single-strain controls
produced a bubble.

This passed the frozen quick-test criterion of at least two of three positive
calls and zero of three negative calls. It confirms that the observed,
coverage-weighted shift graph contains the local strain evidence anticipated
by the sphere model.

## Interpretation

The useful object is not a literal low-dimensional sphere. It is a universal,
implicit state graph with stable node identities and sample-specific flow:

```text
fixed k-mer states
        ↓
observed read walks and edge counts
        ↓
error-edge suppression
        ↓
unitig bands and bounded gap bridging
        ↓
supported divergence and rejoin bubbles
```

The result sharpens the next whole-genome experiment. Reads should first be
partitioned by minimizers or indexed against a pangenome/global unitig graph.
Within each shard, the system should accumulate oriented shift edges and
fragment support, compact the observed paths, and pass candidate bubbles to
the existing frozen local caller. Evaluation should measure the fraction of
current pre-isolated bubbles recovered without coordinates, false bubbles per
megabase, component fragmentation, and read-assignment coverage.

## Reproduction

Run the experiment from the repository root:

```bash
uv run python -m unittest test_kmer_sphere.py
uv run python kmer_sphere_test.py
```

The implementation is in
[`kmer_sphere_test.py`](../kmer_sphere_test.py), the machine-readable output is
[`results/kmer_sphere_quick_test.json`](../results/kmer_sphere_quick_test.json),
and the summary figure is
[`results/kmer_sphere_quick_test.png`](../results/kmer_sphere_quick_test.png).
The run completed in approximately 16 seconds on the recorded Apple M1
environment.
