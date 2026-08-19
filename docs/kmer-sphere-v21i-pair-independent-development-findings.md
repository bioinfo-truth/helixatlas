# V21i pair-independent sphere replay findings

Issue: [#107](https://github.com/bioinfo-truth/helixatlas/issues/107)

## Decision

The frozen V21i development replay passes all 20 gates. The symbolic sphere
carrier is therefore retained, and the result authorizes the design of a new,
genome-disjoint qualification experiment.

This is a development result, not heldout performance. One complete exploratory
wiring pass had already been observed before the reproducible contract was
recorded. The contract says so explicitly, no parameter grid was searched, and
the six reserved V21g accessions remained sealed.

## Question tested

Can an ungrouped read multiset define one pair-independent path equivalence
class `E0`, after which correct mate links contract that class more often than
deterministically broken links, without enumerating paths or admitting new path
members?

The intended data flow was:

`ungrouped oriented reads -> observed sphere graph E0 -> local H1 constraints -> paired-link constraints -> contracted equivalence class`

Mate identity was hidden while building `E0`. Correct and broken pairings were
then evaluated as within-cell controls against the exact same `E0` membership
and state hashes.

## Design and inference boundary

- Independent experimental unit: source genome.
- Development panel: six genomes.
- Nested factors: three local contexts, two fragment geometries, two sample
  types, and two pairing arms.
- Total: 72 cells and 144 correct/broken arms.
- Contexts: substitution, tandem repeat, and donor segment.
- Geometries: gapped narrow and gapped wide.
- Sample types: two-strain and no-target.
- Pair control: correct mates versus a deterministic half-rotation of complete
  R2 records.
- Frozen carrier: `k=20`, locus interval 120:480, distinct-read edge support at
  least 2, paired segment length at least 8 nodes, and insert interval mean plus
  or minus 5 standard deviations.

The declared major sequence is used only as the H0 scaffold for identifying
non-major local edges. No reference candidate strain list is supplied to the
caller, and exact sequence emission is disabled.

## Primary result

| Geometry | Correct pairing | Broken pairing | Correct-minus-broken |
|---|---:|---:|---:|
| Narrow | 61.1% | 5.6% | +55.6 pp |
| Wide | 55.6% | 22.2% | +33.3 pp |

Both frozen primary margins exceeded the +5 percentage-point gate. Every
context-specific margin was nonnegative.

| Geometry / context | Correct | Broken | Delta |
|---|---:|---:|---:|
| Narrow / donor segment | 66.7% | 16.7% | +50.0 pp |
| Narrow / substitution | 83.3% | 0.0% | +83.3 pp |
| Narrow / tandem repeat | 33.3% | 0.0% | +33.3 pp |
| Wide / donor segment | 50.0% | 50.0% | 0.0 pp |
| Wide / substitution | 50.0% | 16.7% | +33.3 pp |
| Wide / tandem repeat | 66.7% | 0.0% | +66.7 pp |

No-target H1 and measured chimera H1 rates were both 0.0 in each geometry.
There were no exact-sequence calls, wrong exact calls, reference candidates,
rank-pruning events, source-reuse violations, or resource-unresolved arms.

## The most important decomposition

The aggregate recovery rate combines two distinct questions:

1. Did local, pair-independent evidence place the truth inside `E0`?
2. If it did, did paired contraction preserve the truth and reject broken
   linkage more often?

Among 36 positive cells, exact truth was represented in `E0` for 21 cells: 11
narrow and 10 wide. Correct pairing preserved truth in all of them, giving
100% recovery on the observable subset for both geometries. This is the
strongest evidence for the sphere contraction architecture.

Truth was absent upstream in 15 positive cells. Pair linkage cannot and should
not manufacture those paths. In addition, 26 positive cells produced a local
alternate H1 class, while only 21 of those classes contained the exact truth.
Thus five cells carried replicated non-major evidence but not the exact truth
path. This points to local denoising, factor-cover construction, and handling of
mixture-compatible unions as the next algorithmic bottleneck.

Wide donor linkage remains the clearest downstream boundary: correct and broken
pairing both recovered 50%, so its context-specific margin sits exactly at the
nonregression boundary. A broad insert interval can leave broken long-range
links compatible even when the local path class is valid.

## Comparison with V21h

| Metric | V21h plugin merge | V21i symbolic sphere | Change |
|---|---:|---:|---:|
| Narrow correct recovery | 50.0% | 61.1% | +11.1 pp |
| Narrow pairing margin | +33.3 pp | +55.6 pp | +22.2 pp |
| Wide correct recovery | 22.2% | 55.6% | +33.3 pp |
| Wide pairing margin | +5.6 pp | +33.3 pp | +27.8 pp |
| Resource-unresolved arms | 10 | 0 | -10 |
| Maximum cell runtime | 5.56 s | 3.11 s | -44.0% |
| Peak RSS | 0.365 GiB | 0.395 GiB | +0.030 GiB |

The comparison is developmental and paired on the same six source genomes; it
is not an external benchmark. Its main meaning is architectural: replacing
explicit member/factor-set handling with graph-plus-symbolic-filter reachability
removed the observed resource abstentions while improving the pairing margin.

## Storage and computation audit

| Quantity | Maximum observed |
|---|---:|
| Persistent sphere states | 610 |
| Persistent sphere edges | 621 |
| Paired symbolic constraints | 9 |
| Transient visited filter states | 37,989 |
| Transient peak frontier | 142 |
| Concrete paths retained or emitted | 0 |
| Cell runtime | 3.11 s |
| Process peak RSS | 0.395 GiB |

Every merged output was certified as a subset of its input equivalence class.
Constraint application left the base graph state count unchanged, read-order
permutation left `E0` invariant, and correct/broken arms shared identical
pair-independent hashes. State exploration occurred only as transient
reachability work; candidate paths were never stored.

Edge replication also now counts an edge at most once per read. A tandem repeat
traversed repeatedly by one read therefore cannot falsely satisfy the
distinct-read support threshold.

## Interpretation

The replay supports the user's proposed representation: observed k-mers and
their sphere order are sufficient as a compact path carrier, while paired reads
act as remote constraints that contract, but never create, explanations. The
absence of state explosion in this panel is not merely a low-memory result; it
shows that the useful computational object is graph/filter reachability rather
than a materialized path list.

It does not yet establish a production caller. Exact identity remains disabled,
15 positive cells are upstream-unobservable under the current local class
construction, and wide donor links remain weakly discriminative. These are
explicit conditional boundaries, not reasons to fall back to ranked candidate
strain enumeration.

## Recommended next experiment

Create a newly sourced, genome-disjoint qualification panel and keep it sealed
until the complete protocol is frozen. Before opening it, improve only the
pair-independent `E0` builder on the current development panel:

1. expose quality-aware denoise opinions as weights or annotations rather than
   destructive path creation;
2. represent compatible local factor unions so one noisy or mixture-derived
   edge does not force the entire truth path out of `E0`;
3. preserve the paired plugin as an intersection-only opinion;
4. retain the observable-subset decomposition as a required report;
5. predeclare a specific wide-donor discrimination gate for the new panel.

Machine-readable artifacts:

- [Frozen development contract](../results/kmer_sphere_v21i_pair_independent_development_contract.json)
- [Full 144-arm replay](../results/kmer_sphere_v21i_pair_independent_development.json)
- [Architecture pilot](../results/kmer_sphere_v21i_symbolic_path_automaton_pilot.json)

