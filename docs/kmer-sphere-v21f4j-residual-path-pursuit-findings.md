# V21f4j findings: candidate-free residual sphere-path pursuit

## Outcome

V21f4j provides the first direct positive result for the nested explanation
proposed after V21f4i.  Without receiving or enumerating any strain sequence, the
solver recovered the exact alternate path in all three positive mechanism cases,
called H1 in all three, and made no H1 call in their matched no-target controls.
Every positive net gain exceeded its matched control.

The frozen pilot nevertheless **does not pass in full**.  Only one of three
correct-link positive scores exceeded its broken-link control, below the required
two.  The result therefore validates candidate-free residual path discovery and
the H0/H1 presence decomposition in these examples, but not the claimed extra
information from paired-end linkage.

## Primary results

| Mechanism / geometry | Correct positive net gain | Matched no-target | H1? | Exact alternate path? | Broken-link net gain |
|---|---:|---:|---|---|---:|
| substitution / abutting | 30.530 | 0 | yes | yes | 19.359 |
| tandem repeat / gapped narrow | 9.294 | 0 | yes | yes | 24.359 |
| donor segment / gapped wide | 12.336 | 0 | yes | yes | 12.808 |

Frozen gate summary:

| Gate | Observed | Required | Result |
|---|---:|---:|---|
| Positive distinct residual paths | 3/3 | 3/3 | pass |
| Positive H1 calls | 3/3 | >=2/3 | pass |
| Correct no-target H1 calls | 0/3 | 0/3 | pass |
| Positive gain above matched null | 3/3 | 3/3 | pass |
| Exact recovered truth paths | 3/3 | >=2/3 | pass |
| Correct gain above broken links | 1/3 | >=2/3 | **fail** |
| Maximum expanded graph states | 35,934 | <=250,000 | pass |
| Reference candidates used | 0 | 0 | pass |
| Deterministic / peak RSS | yes / 0.338 GiB | yes / <=2 GiB | pass |

## What changed relative to V21f4i

V21f4i asked whether a fixed truth candidate beat a fixed competitor.  That
identity comparison failed against matched null because many supposedly exclusive
edges were actually ordinary major-strain edges omitted from one candidate.

V21f4j does not begin with either identity.  It first discovers the depth-leading
path from the observed sphere and then asks whether the remaining events justify
one added connected path:

`H0 = major path + base error`

`H1 = H0 + one residual entrance-to-exit path`

Only non-major edges repeated across independent fragment IDs reward the residual
search.  Shared edges provide connectivity but no new evidence.  After a path is
found, a binomial likelihood compares residual-path-specific fragments with
major-path-specific fragments under the caller-visible quality error rate.  One
multiple-search description-length penalty is charged per residual block.

This separation matters: presence is inferred before identity, and exact truth is
used only as an evaluation label after inference.

## Mechanistic detail

The correct-link residual evidence was coherent in all three mechanisms:

| Mechanism | Residual-only fragments | Major-only fragments | Replicated specific edges | Residual blocks | likelihood gain | MDL penalty |
|---|---:|---:|---:|---:|---:|---:|
| substitution | 7 | 15 | 50 | 1 | 37.458 | 6.929 |
| tandem repeat | 3 | 6 | 38 | 1 | 16.222 | 6.929 |
| donor segment | 4 | 16 | 70 | 1 | 19.265 | 6.929 |

The important unit is not “50 independent substitution observations.”  Adjacent
21-mer edges around one change are correlated.  They guide a coherent graph path;
the likelihood itself counts each fragment once and the event is charged as one
searched residual block.  This prevents an individual read from manufacturing
dozens of independent votes.

## Efficiency interpretation

The implementation performs two bounded graph searches: one for the major path and
one for the best residual augmentation.  It never materializes all entrance-to-exit
paths and never indexes a reference strain catalogue.  In this pilot the maximum
work was 35,934 expanded states, far below the frozen 250,000-state bound.

This supports the proposed scaling argument with one qualification.  Work is
independent of the *number of named reference strains*, but is not literally
independent of all sequence complexity.  It scales with local path length, beam
width, observed branch degree, repeat allowances, and the number of residual graph
events.  Repetitive regions can still enlarge the active search frontier.

## Why the broken-link gate failed

The current search uses pair identity to deduplicate edge support, but it does not
yet fit the ordered joint placement or insert-length likelihood of the two mates.
Rotating R2 therefore leaves the edge graph almost unchanged and can even change
which edge-support sets overlap.  In the tandem case the broken arm selected an
incorrect residual path with five residual fragments and a higher net gain; in the
donor case it retained the exact path with nearly unchanged gain.

Thus the failure is attributable to an algorithmic boundary, not a lack of
alternate-path sequence evidence: V21f4j discovers paths from repeated edges, but
does not yet use paired-end geometry to decide whether those edges belong to the
same physical fragments in a compatible order and distance.

## Limitations and next test

Two matched no-target controls had no complete entrance-to-exit major path and
correctly returned `non_identifiable`; only the donor no-target provided a complete
H0 and returned `h0_sufficient`.  Therefore 0/3 false H1 calls is encouraging but
is not yet a strong specificity estimate.  A broader test must require an
identifiable H0 in the null arm rather than treating abstention as an ordinary
negative.

The next implementation should leave path discovery frozen and add a conditional
fragment-placement layer after the residual path is proposed:

1. map both mates jointly to major and residual paths;
2. integrate over tied placements in repeats;
3. score mate order and insert-length likelihood under each path;
4. count every physical fragment once and compare correct versus broken links;
5. expand only after the three positive and three H0-identifiable null examples
   show a clear paired-link signal.

No broader development-panel validation or held-out opening is authorized by this
failed full gate.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4j-residual-path-pursuit-preregistration.md`
- implementation: `helixatlas_path/residual_path.py`
- frozen contract: `results/kmer_sphere_v21f4j_residual_path_pursuit_contract.json`
- development result: `results/kmer_sphere_v21f4j_residual_path_pursuit.json`
