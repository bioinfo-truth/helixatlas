# K-mer sphere quick-test preregistration

Status: frozen before running `kmer_sphere_test.py`.

## Claim under test

For fixed k, every oriented k-mer is a fixed state and a one-base shift is a
directed transition. A read is a short walk, and a complete genome is a long
walk, through this universal state graph. Biological evidence is expected to
reside in the nodes and edges actually traversed by reads, together with their
fragment support, rather than in an unweighted embedding of the complete
universal graph.

The exact graph is the directed de Bruijn state graph with k-mer nodes. It is
closely related to the existing Unitig–Bubble graph, which uses (k−1)-mers as
nodes and k-mers as edges. The two representations encode the same ordered
shift transitions.

## Frozen tests

The random seed is 20260803. The main state size is k = 21, with k = 15 used
as a sensitivity condition for sparse whole-genome reads.

The toy universal-graph test explicitly constructs every node and edge for
k = 4. It records node and edge counts, in/out degree, strong connectivity,
and directed diameter. It is expected to verify the shift construction while
also demonstrating that the unweighted universal graph is too homogeneous
and short-diameter to serve directly as a biological distance metric.

The complete-genome walk test streams the longest HDE06 contig through the
implicit k = 21 state graph. Every consecutive valid k-mer pair must equal the
one-base shift transition calculated from the first node and the newly
appended base. Any violation falsifies the implementation.

The local-versus-global linkage test has two paired conditions. The local
condition uses 50 shared unique HDE06–HDE04 anchors with eleven 5 bp-spaced
reads per isolate and locus. The global condition contains 250 randomly
sampled read pairs from each of DSM 18205, HDE06, and HDE04, with a 0.2%
substitution error rate and no locus grouping. Both conditions are evaluated
with the same node-overlap and shift-edge-overlap retrieval rules. Locus and
strain labels are evaluation-only. The primary contrast is the fraction of
reads with any graph-overlap neighbor and the top-neighbor same-locus or
same-strain rate.

The density sweep samples forward 150 bp reads from a fixed 20 kb HDE06
interval at coverage 0.1×, 0.5×, 1×, 2×, 5×, and 10×, with error rates 0 and
0.2% and three independent replicates. Responses are true sphere-edge recall,
false-edge fraction, largest connected component fraction, and longest
contiguous reference run. Raw edges and edges supported at least twice are
reported separately. Coverage conditions are blocked by replicate and interval
so the comparison is paired.

The local bubble control uses a 2 kb random major sequence and a minor
sequence with a 30 bp substituted tract. Three 20×/5× positive libraries and
three 20×/0× negative libraries are simulated at 0.2% error. The frozen
Unitig–Bubble configuration is k = 21, minimum edge count = 2, and minimum
independent fragments = 3. A promising mechanism result requires at least two
of three positive bubble detections and zero of three negative calls.

## Interpretation rules

Passing the genome-walk invariant proves that the fixed state construction is
correct, not that it is by itself a useful embedding. High local linkage
together with weak global linkage supports the trajectory interpretation:
dense homologous reads create observable paths, while sparse non-overlapping
reads remain disconnected as they should. Increasing path recovery with
coverage supports band density as an observability condition.

The experiment does not test a literal low-dimensional sphere embedding. A
geometric visualization is considered secondary to the fixed node identity,
directed shift edges, and observed traversal weights. It also does not solve
whole-genome candidate-locus discovery; it tests whether the proposed state
space is a sound substrate for that next stage.
