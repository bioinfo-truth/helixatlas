# V21f5b findings: error-aware path-set class before identity selection

Issue: [#82](https://github.com/bioinfo-truth/helixatlas/issues/82)

## Decision

V21f5b validates the new inference order and fixes the known V21f5a false
unique, but the frozen fresh confirmation **does not pass**. The implementation
is worth retaining as a safety and representation improvement; it does not
authorize V21g or a production caller.

```mermaid
flowchart LR
    E[Observed sphere edges and paired fragments] --> C[Exact minimum path sets]
    C --> J[Baseline plus leave-one-physical-fragment-out states]
    J --> H[Error-aware strain/path-set hypothesis class]
    H --> R{Same depth-supported winner in every state?}
    R -->|yes| U[Unique strain or strain combination]
    R -->|no| Q[Equivalence class with variable intervals]
    P[Independent artifact-aware presence gate] --> U
    P --> Q
```

The equivalence class is now the primary structural result. Unique identity is
a later convergence claim, not a result that is first emitted and then revoked.

## Implemented mechanism

- Compatible linkage classes supported by exactly one physical fragment are
  grouped by fragment ID.
- The exact minimum path cover is recomputed for the baseline and after removing
  all exclusive linkage obligations of each singleton fragment in turn.
- The union of minimum single-path or multi-path explanations forms the
  error-aware hypothesis class.
- Multiplicity-adjusted event-depth MAD ranks explanations inside each state.
  A multi-member state requires at least three event depths and a margin of 0.5.
- A single strain or strain combination is reportable only when the same winner
  is obtained in every admissible state. An unlinked state can expand the class
  but cannot certify unique identity.
- Artifact-aware presence remains independent. Replicated events are never
  deleted, and no truth, reference candidates, source labels, or permutation
  nulls enter the caller.

## Revealed V21f5a replay

All 56 original pair multisets were reproduced exactly.

| Endpoint | Result |
|---|---:|
| Identity-observable positives | 23 |
| Known false unique | demoted to 2-member equivalence |
| Truth retained in known failure | yes |
| Observable incorrect unique | 0 |
| Prior correct unique calls | 14 |
| Still stable correct unique | 9/14 |
| Truth retained from prior correct unique | 14/14 |
| All prior truth-reporting calls retained | 21/21 |
| Cells with expanded hypothesis classes | 15 |
| Singleton fragments tested | 85 |
| Control H1 / unique | 0 / 0 |
| Resource-bound failures | 0 |

This is the intended trade: five formerly correct unique calls become honest
truth-containing equivalence classes, while the known wrong unique disappears.
The change improves calibration without losing the true path from any previously
correct report.

For the known failure, removing the deciding fragment produces two structurally
optimal paths. Their multiplicity-adjusted event-depth medians are both 2.0 and
their MAD values are both 1.0. The second-stage evidence therefore cannot select
one, so the result correctly remains a two-member class.

## Frozen fresh confirmation

The contract was frozen at SHA-256
`9520da1af7c9ed9d63557d5d8cf6dc856dd630902404a38b3a82ec263be647ef`
before fresh read outcomes were generated. It contained four unused genomes,
eight geometry-only loci, 32 positives, and 24 controls.

| Endpoint | Frozen gate | Result | Pass |
|---|---:|---:|:---:|
| Singleton-sensitive identity-observable rows | >=4 | 6 | yes |
| Wide-linkage identity-observable rows | >=4 | 3 | **no** |
| Evaluable genome-locus-condition units | >=4 | 9 | yes |
| Cells exercising singleton fragments | >=8 | 13 | yes |
| Expanded hypothesis classes | >=1 | 12 | yes |
| Unit-macro presence H1 coverage | >=0.65 | 0.889 | yes |
| Unit-macro truth-reported recovery | >=0.70 | 0.889 | yes |
| H1-conditional truth reported | >=0.80 | 1.000 | yes |
| Unit-macro correct stable unique | >=0.20 | 0.111 | **no** |
| Observable incorrect unique | 0 | 0 | yes |
| Control H1 | 0 | 1 | **no** |
| Control unique | 0 | 0 | yes |
| Resource failures / identity leaks | 0 / 0 | 0 / 0 | yes |
| Peak RSS | <=2 GiB | 0.339 GiB | yes |

Among the nine identity-observable positives, one was presence-H0, seven were
truth-containing fragment-error equivalence classes, and one was a correct
stable unique path. Among the eight observable H1 calls, truth was retained in
8/8; reported class sizes were 1--5 with median 2. Thus the new layer is safe
and informative, but the current evidence rarely justifies exact strain
selection.

## Attribution of the three failed gates

### 1. Wide-insert undercoverage is primarily data/observability limited

Only 3/16 wide-linkage positive rows observed every truth-path edge, compared
with 10/16 singleton-sensitive rows. Presence observability was 6/16 in both
conditions. At 2x alternate depth, a 420-bp fragment supplies valuable entrance
and exit linkage, but its two 150-bp reads leave an unsequenced interior; the
current observed-edge graph cannot instantiate an alternate internal path when
other fragments do not cover the missing edges. This does not refute the value
of long-range paired constraints. It shows that long-range linkage and local
path coverage are separate requirements in the current representation.

### 2. Low stable-unique recovery is mostly honest non-identifiability

The caller retained truth in 8/8 observable H1 calls, but seven calls contained
two to five admissible paths after the single-fragment error envelope was
constructed. Local depth MAD did not provide a stable margin across all states.
Forcing a winner would recreate the V21f5a failure mode. The next resolver needs
additional replicated evidence, not a looser uniqueness threshold.

### 3. The single control H1 is an upstream correlated-error failure

The failing control was a systematic-cycle-error sample at
`GCF_026015485.1_v21f5b_2`. It passed the inherited presence gate, but V21f5b
reported a ten-member equivalence and no unique identity. It had zero singleton
fragments to jackknife: the error was deliberately repeated across multiple
fragments at the same cycles. A leave-one-fragment certificate cannot model this
correlated background. Base qualities, read-overlap consensus, and recurrent
cycle position must be incorporated into the presence/error model before the
hypothesis class is built.

## Main conclusions

1. The user's proposed inference order is confirmed as the cleaner architecture:
   construct an error-aware strain/combination class first, then ask whether
   independent evidence makes one explanation stable.
2. V21f5b removes the known false unique and produces zero fresh incorrect
   unique calls without losing truth from prior correct reports.
3. The current bottleneck has shifted from path enumeration to evidence quality:
   correlated sequencing errors at the presence layer, missing interior path
   coverage for wide inserts, and weak within-class resolving power.
4. Paired reads still provide strong path compression, but a pair cannot reveal
   bases in its unsequenced insert. Multiple overlapping pairs or a template-free
   graph representation of conditional interior alternatives is required.
5. V21g remains sealed because the frozen confirmation failed three gates.

## Recommended next boundary

Keep V21f5b's class-first representation. The next experiment should target the
two independent missing evidence channels:

1. add a quality/overlap/cycle-aware correlated-error likelihood to the presence
   and hypothesis layers, and require repeated variants to be consistent in
   genomic coordinates but not concentrated at the same read cycles;
2. represent a wide fragment as an entrance--exit interval constraint over a
   conditional sphere subgraph, so missing interior bases remain explicit
   alternatives rather than causing `no_linked_event_evidence`;
3. test those changes first on the one systematic-error control and a small set
   of the frozen wide-insert undercoverage examples, then preregister a new fresh
   panel only after a clear positive signal.

## Artifacts

- Preregistration: `docs/kmer-sphere-v21f5b-fragment-error-class-preregistration.md`
- Development replay: `results/kmer_sphere_v21f5b_fragment_error_class_development.json`
- Frozen contract: `results/kmer_sphere_v21f5b_fragment_error_class_contract.json`
- Fresh confirmation: `results/kmer_sphere_v21f5b_fragment_error_class_confirmation.json`
- Implementation: `helixatlas_path/fragment_jackknife.py`

