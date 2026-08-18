# V21f4w findings: geometry-blocked fresh-locus confirmation

## Decision

V21f4w failed three frozen gates and therefore does not close the adaptive-branch
coverage gap or authorize a V21g readiness review.  Geometry-only blocking did
successfully enrich fresh adaptive activations, and the certificate prevented two
unstable H1 identities from being reported.  The failure is instead a deeper
search-completeness result: equality at two adjacent history quotas is not enough
to prove that the relevant evidence-compatible path space has been represented.

V21g accessions and outcomes remained sealed.  V21f4t, V21f4u, and V21f4w remain
frozen failures; V21f4v remains a formal non-regression pass whose adaptive branch
was not exercised in its own confirmation.

## Prospective design

Sixteen new loci were selected from four revealed non-V21g genome blocks.  Within
each genome, four positions were selected before read simulation and allocated
2:2 by a seeded permutation:

- predicted-high: 6-base motif, maximum path-neutral history count 684;
- companion: 10-base motif, maximum history count 108.

Each locus received eight nested stress-condition seeds, one positive sentinel,
and one each of three control types, for 192 cells.  Genome by locus was the
independent unit; technical seeds were repeated measurements.  Neither geometry
selection nor stratum assignment used simulated reads or caller outcomes.

## Frozen result

| Endpoint | Result | Gate | Decision |
|---|---:|---:|---|
| High-pressure stress path-observable | 13 | at least 4 | pass |
| Companion stress path-observable | 13 | at least 4 | pass |
| High-pressure escalated cells | 3/64 | at least 2 | pass |
| High-pressure escalating units | 3 | at least 2 | pass |
| Companion escalated cells | 0/64 | descriptive | — |
| High-minus-companion escalation rate | 0.0469 | at least 0.02 | pass |
| Presence-observable escalated high cells | 3 | at least 1 | pass |
| Escalated terminal stability | 1/3 = 0.333 | at least 0.80 | **fail** |
| Presence-observable escalated reported-H1 truth | 0 | at least 0.95 | **fail** |
| Overall path-observable proposal recall | 32/33 = 0.970 | at least 0.90 | pass |
| Presence-observable H1 coverage | 15/19 = 0.789 | at least 0.80 | **fail** |
| H1-conditional component truth | 15/15 = 1.00 | at least 0.95 | pass |
| Presence-unobservable H1 | 0 | 0 | pass |
| Uncertified reported H1 | 0 | 0 | pass |
| No-target / systematic / chimera H1 | 0 / 0 / 0 | 0 each | pass |

All operational gates passed.  Expanded-state work was 1.401 times the
fixed-three first-stage work, peak RSS was 0.343 GiB, output was deterministic,
and reference-candidate count was zero.  Runtime totaled 24.97 seconds with a
0.067-second median per cell.

## What the three adaptive cells showed

All three were independently selected high-pressure loci and were both path- and
presence-observable.

| Fresh cell | History 3 | History 6 | History 8 | Frozen output |
|---|---|---|---|---|
| `GCF_026015565.1_v21f4w_4` | H0, truth absent | H0, truth absent | H0, truth absent | stable H0 |
| `GCF_009494105.1_v21f4w_4` | wrong H1, 4 components | truth H1, 7 | truth H1, 8 | search-incomplete ambiguity |
| `GCF_009695805.1_v21f4w_2` | molecule/cycle ambiguous | wrong H1, 3 | truth H1, 5 | search-incomplete ambiguity |

The two changing component sets were handled correctly: neither emitted an H1.
This is direct fresh evidence that the certificate prevents a truncated candidate
space from becoming a false strain identity.

The stable-H0 cell exposes the certificate's limit.  Post-outcome diagnostic
search remained H0 with truth absent at histories 12 and 16; at history 24 it
became H1 but still did not contain truth.  Thus a longer fixed schedule would not
have repaired the cell and could have introduced a false component.  The other
two cells eventually retained truth, but their component sets continued changing
beyond the frozen 6-to-8 comparison.

These diagnostics cannot change the frozen result.  They demonstrate that
component plateaus can be temporary and that arbitrary quota widening is unsafe.

## Observability estimand audit

One of the 19 presence-observable positives had only 93.7% of truth edges
observed.  Truth injection showed replicated biological-event evidence, but the
exact full path could not be constructed from the observed sphere.  Therefore:

- **presence-observable** means the data support existence of the truth-specific
  biological events if the path is evaluated;
- **identity-observable** must require both path observability and presence
  observability before exact component identity or exact-path H1 coverage is
  expected.

The joint identity-observable stratum contained 18 cells, with H1 coverage 15/18
= 0.833 and truth identity 15/15 = 1.00.  This post-outcome denominator correction
is explanatory only; it does not repair the failed frozen presence-coverage gate,
and the two unstable plus one stable-H0 adaptive cells remain unresolved.

## Main conclusion

The geometry hypothesis was validated, but the quota-stability hypothesis was
not.  Search effort should still scale with locally ambiguous sphere events rather
than a strain catalogue, but completeness must be defined by evidence closure,
not by repeated agreement at two capacity settings.

The next mechanism should enumerate equivalence classes of observed
strain-specific edges and fragment-linkage constraints.  For every evidence class,
the frontier must retain at least one compatible path history through the next
reconvergence.  Search can stop only when all observed classes are represented or
when a structural bound proves them incompatible; otherwise it must return
`search_incomplete_ambiguous`.  This creates a finite stopping target tied to the
number of anomalous events and linking fragments, not to an arbitrary history
quota or theoretical strain count.
