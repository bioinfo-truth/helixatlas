# V21r matched-seed E0 observability findings

Issue: [#118](https://github.com/bioinfo-truth/helixatlas/issues/118)

## Decision

V21r passed all 10 frozen integrity and resource gates, but triggered the
preregistered systematic narrow-geometry alarm.  Narrow E0 truth membership was
58.6% versus 78.2% for wide, a genome-macro difference of -19.7 percentage
points.  Every one of the six independent genomes favored wide; the one-sided
exact genome sign-flip p-value was 0.015625.

The V21q 9/18 narrow and 16/18 wide reference counts both lie inside the V21r
24-seed empirical ranges.  V21q was therefore not an exceptional seed draw, even
though seed variation remains substantial.  The result does not reinterpret the
failed V21q qualification and does not automatically authorize the planned
multi-coordinate repeat-equivalence development.  It stops for scientific
discussion.

## Frozen design and primary result

V21r reused the six consumed V21q genomes and 18 loci as revealed development
material.  Twenty-four technical seeds were nested within genome and locus.  A
common-random-number latent schedule was generated before applying the two frozen
insert distributions, producing 432 genome/locus/seed blocks with exactly matched
narrow and wide pair counts and 864 total cells.  Only pair-independent E0 and the
coordinate-lifted resolution equivalence were built; paired refinement, denoise,
cover merge, ranking, and H1 calling were excluded.

| Metric | Narrow | Wide |
|---|---:|---:|
| E0 truth membership | 253/432 (58.6%) | 338/432 (78.2%) |
| mean raw truth-edge fraction | 97.67% | 98.50% |
| cells with a replicated specific factor | 262/432 (60.6%) | 341/432 (78.9%) |
| E0 membership given a factor | 253/262 (96.6%) | 338/341 (99.1%) |
| per-seed observable-cell range, out of 18 | 7–14 | 8–17 |
| per-seed median, out of 18 | 10.0 | 14.5 |

Genome-specific narrow-minus-wide differences ranged from -13.9 to -23.6
percentage points.  Because technical seeds and loci are nested repeated
measurements, the primary exact test used the six genome-level differences rather
than treating all 432 blocks as independent biological replicates.

The matched block table was strongly asymmetric:

| Narrow / wide E0 status | Blocks |
|---|---:|
| accepted / accepted | 240 |
| absent / absent | 81 |
| absent / accepted | 98 |
| accepted / absent | 13 |

## Attribution

The dominant boundary occurs before path inference: the current E0 rule requires
an alternate-specific sphere edge to be supported by at least two reads before it
can create a factor.  A replicated specific factor was absent in 170 narrow cells
but only 91 wide cells.  Among the 98 blocks accepted only under wide geometry, 88
of the paired narrow cells had no replicated specific factor.

Once a factor existed, the coordinate-lifted resolution language retained the
truth in 96.6% of narrow and 99.1% of wide cells.  Only one of 864 cells had full
raw truth-edge observation, boundary anchors, and a compatible factor but still
failed exact E0 truth membership.  Thus the 19.7-point geometry difference is not
primarily a path-filtering or state-enumeration failure.  It is an interaction
between low-depth read placement and the replicated-edge admission rule.

The two geometries have the same mean insert (420 bases) but different insert
standard deviations (15 versus 60 bases).  Under matched latent draws and equal
pair counts, the broader insert distribution spreads mate endpoints over more
local coordinates.  At the frozen 4x alternate depth this more often samples
alternate-specific edges twice.  The raw mean truth-edge fraction changes by only
0.82 points, but the hard replication threshold turns that small breadth change
into an 18.3-point difference in factor availability.

This is best classified as a data-algorithm interface boundary:

- the immediate cause is natural read placement under the library geometry;
- the amplification is caused by the minimum-two-read E0 factor rule;
- the downstream resolution-equivalence algorithm is conditionally reliable;
- there is no evidence of state explosion or resource exhaustion.

## Resource and integrity result

- exact schedule, accessions, contexts, seeds, and matched pair counts: passed;
- caller stages excluded: passed;
- resource-unresolved cells: 0;
- maximum stored state count: 7,135/200,000;
- maximum cell time: 3.07/10 seconds;
- peak RSS: 0.460/2 GiB.

## Boundary and next decision

V21r tests one fixed simulation envelope: 150-base reads, 10x major plus 4x
alternate depth, mean insert 420, and insert SD 15 or 60 across three synthetic
local contexts.  It does not establish that wider insert distributions are
universally superior, nor does it test a change in mean insert, real sequencing
batches, abundance gradients, or production sensitivity.

The smallest next experiment is a separately frozen caller-independent
depth-by-geometry response audit.  It should determine whether the replicated-edge
gap disappears at a modest increase in alternate depth or remains a structural
property of narrow libraries.  Only after that result should the program choose
between a supported operating-envelope restriction and an algorithmic replacement
of the hard replicated-edge admission rule.  Multi-coordinate repeat equivalence
remains independently motivated by the V21q tandem-repeat case, but it should not
be started automatically while the broader E0 admission alarm is unresolved.
