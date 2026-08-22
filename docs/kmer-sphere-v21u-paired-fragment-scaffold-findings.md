# V21u persistent paired-fragment scaffold findings

Issue: [#121](https://github.com/bioinfo-truth/helixatlas/issues/121)

## Decision

Retain the persistent fragment-scaffold representation and make the next
prototype a local joint-consistency merger. The old placement-only paired
opinion is insufficient on this development panel because every read has one
coordinate interpretation, but the same pairs still provide useful persistent
phase structure once their endpoints are allowed to attach to growing path
covers.

This is a revealed-development architecture replay, not qualification. The
production caller remains unchanged.

## Implemented representation

```mermaid
flowchart LR
    P[physical paired fragment] --> S[persistent scaffold identity]
    S --> E1[first observed endpoint]
    S --> B[symbolic unresolved bridge]
    S --> E2[second observed endpoint]
    R[independent raw reads] --> C[existing local path covers]
    C --> L[endpoint lift and inward growth]
    E1 --> L
    E2 --> L
    L --> Q[smaller local path-equivalence subset]
```

One physical molecule owns one scaffold. Each coordinate interpretation keeps
the two endpoint placements, insert-distribution weight, endpoint sphere nodes,
and an unresolved bridge length. The bridge is not spelled as sequence.

As ordinary reads form existing V21t path covers, a scaffold endpoint can lift
onto an existing path-event alternative. A cover that extends from an endpoint
toward the other mate reduces the unresolved bridge span. This is the concrete
meaning of reads “growing on the skeleton.” It does not permit a pair to create
an unobserved middle path.

When repeated sequence creates multiple placements, the existing bounded soft
insert relation still reweights those interpretations. When placements are
unique, the relation is constant and omitted, but the scaffold persists.

## Frozen 18 + 18 replay

The replay used the V21t development slice: technical seed `2026082103`,
`gapped_narrow`, 18 two-strain cells, and their 18 matched-major-only shadows.

| Measure | Two-strain | Matched-major-only |
|---|---:|---:|
| Physical fragment scaffolds | 498 | 373 |
| Scaffolds lifted to at least one path event | 160 | 101 |
| Event-to-event path constraints | 8 | 8 |
| Interpretations whose bridge shrank | 34 | 0 |
| Total bridge reduction, sphere shifts | 981 | 0 |
| Frozen truth retained | 10/10 fully observable; 6/6 substitutions | 0/18 |

The 34 growing interpretations occurred in 11 positive cells. All ten fully
truth-edge-observable cells had at least one scaffold touching the exact truth
cover, with 36 truth-touching scaffolds in total.

All 36 cells had unique placement interpretations. Consequently, the
placement-only insert plugin published zero informative relations. Truth rank,
local margin, and Top-K state were unchanged in every cell. This is expected:
V21u currently records scaffold structure but does not yet feed multi-scaffold
joint consistency into scoring.

## Interpretation

The replay separates three concepts that had previously been conflated:

1. **Scaffold existence is not strain evidence.** Both positive and no-target
   samples contain many physical fragments and lifted endpoints.
2. **A single event-to-event link is also not sufficient.** Both arms produced
   eight such constraints, so their mere count is not discriminative.
3. **Coherent inward path growth is the promising signal.** It appeared in 11
   positive cells and no matched-major-only cells in this development replay.
   This is a mechanism observation, not a calibrated calling rule, because the
   same data were used to design and inspect the representation.

The strongest result is therefore architectural rather than a caller accuracy
gain: paired fragments can be registered early as topology while their
influence is deferred until raw reads have improved local resolution. This
reconciles the “paired-link first” and “paired-link late” views. Identity and
connectivity are early; commitment and scoring are late.

## Safety and complexity

- No component or alternative was created or deleted.
- Exact duplicate molecule rows collapse to one scaffold; conflicting content
  under one molecule ID is rejected.
- The symbolic bridge never becomes an invented sequence.
- Pair and opinion order are exactly invariant in the targeted tests.
- Maximum scaffold interpretations per molecule were 1 on the replay.
- Maximum path constraints per scaffold were 1.
- Maximum placement-network assignment count was 1; no global hypothesis
  product was formed.
- Maximum cell runtime was about 0.016 seconds and peak RSS was about 0.33 GiB.

## Next implementation boundary

The next merger should consume local scaffold opinions jointly, without turning
them into hard gates:

- retain each path equivalence class as the carrier;
- let sequence/quality, cover growth, insert geometry, and paired phase publish
  independent local factors against one snapshot;
- combine several fragments by local message passing or a bounded local Top-K;
- reward mutually consistent alternative combinations and learn down-weighted
  states for inconsistent regions;
- count read sequence evidence once, so a scaffold cannot duplicate the
  support already supplied by its two reads;
- leave unresolved bridges as equivalence classes and stream any concrete path
  enumeration only at the final boundary;
- validate the observed bridge-growth separation on unseen seeds before using
  it as a caller feature.

The immediate success criterion is not “paired evidence changes rank.” It is:
multiple independent scaffolds reduce a local equivalence class while retaining
all observable truth alternatives, leaving matched-major-only truth absent, and
keeping local state bounded.
