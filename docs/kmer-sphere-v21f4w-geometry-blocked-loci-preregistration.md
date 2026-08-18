# V21f4w preregistration: geometry-blocked fresh-locus confirmation

## Question

V21f4w asks whether the frozen V21f4v `3 -> 6 -> 8` history escalation is
independently activated and stable on fresh loci whose sphere-path geometry
predicts high reconvergence pressure before any reads are simulated.  A paired
low-pressure locus stratum tests whether enrichment is structural rather than a
generic consequence of additional technical draws.

## Design-time geometry score

For the predefined 8-copy interrupted alternate, construct the union de Bruijn
graph of the 160-base major and alternate paths at k=21.  Starting at their shared
entrance, propagate path-neutral walk counts for the fixed 140 edge corridor.  The
score records the maximum number of simultaneous partial histories and the
maximum number reaching one node at the same step.  Counts are capped at one
billion for bounded arithmetic.

The score accepts sequences only.  It cannot accept simulated reads, coverage,
qualities, fragment identities, observability labels, caller results, or reference
candidate strains.  A locus is predicted high pressure when its maximum total
history count is at least the frozen 512-state initial frontier width.

Revealed development may verify only that both historical V21f4t/V21f4u misses
fall in the high-pressure stratum.  It cannot tune the 512 threshold or count as
fresh confirmation evidence.

## Blocking and fresh-locus allocation

Use the four already revealed, non-V21g V21f4t genomes as blocks.  Genome reuse
holds broad background constant so the study specifically tests fresh locus
geometry; it is not a fresh-genome validation.  Within each genome:

1. exclude every prior V21f4t locus plus a 3 kb buffer;
2. generate eligible 600-base loci from a seeded permutation of genomic
   positions, requiring A/C/G/T only, unique entrance and exit nodes, and valid
   6- and 10-base motifs;
3. take four mutually separated loci before caller outcomes exist;
4. allocate two loci to the predicted-high 6-base motif and two to the companion
   10-base motif using a second seeded within-genome permutation.

The independent unit is genome by locus, blocked by genome.  Technical seeds are
nested repeated simulations and are never counted as independent loci.

## Cells

Each of the 16 fresh loci contributes:

- eight technical draws of the 8-copy interrupted, 0.5x alternate, 220 bp insert,
  constant-quality stress condition;
- one 3-copy interrupted, 2x alternate, 420 bp insert, constant-quality sentinel;
- one no-target, one systematic-cycle-error, and one heterogeneous-chimera
  control.

This yields 144 positive and 48 control cells.  Cell execution order is frozen by
a SHA-256 seeded permutation.  Controls and the sentinel are balanced across the
two geometry strata.

## Frozen caller

Run V21f4v unchanged.  Start with three histories per node and a 512-to-768 beam
expansion.  Only a final saturated frontier with observed node reconvergence may
run history levels six and eight.  H1 from an escalated search is reportable only
when the artifact-presence state and complete unordered component hash set agree
at levels six and eight; otherwise report `search_incomplete_ambiguous`.

## Conjunctive gates

- at least four path-observable stress cells in each geometry stratum;
- at least two high-pressure stress cells from at least two genome/locus units
  activate history escalation;
- high-minus-companion stress escalation rate at least 0.02;
- at least one presence-observable escalated high-pressure cell;
- at least 0.80 of escalated cells terminally stable;
- truth retained in at least 0.95 of presence-observable, reportable escalated H1;
- overall path-observable proposal recall at least 0.90 and no loss of a
  same-draw fixed-three truth proposal;
- overall presence-observable H1 coverage at least 0.80 and conditional component
  truth at least 0.95;
- zero presence-unobservable H1 and zero uncertified reported H1;
- zero no-target, systematic-error, and chimera H1 and zero false unique control;
- maximum history level eight, total expanded-state ratio at most 2.0 relative to
  fixed-three first-stage work, peak RSS at most 2 GiB, deterministic output, and
  zero reference candidates.

## Stopping rule

Any failed gate freezes V21f4w without post-outcome changes to geometry selection,
technical seeds, history schedule, or thresholds.  A pass closes the identified
adaptive-branch coverage gap and supports a separate V21g readiness decision; it
does not itself open or inspect V21g.  All reserved V21g accessions remain sealed.
