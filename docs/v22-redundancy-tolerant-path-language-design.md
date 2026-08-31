# V22 redundancy-tolerant PathLanguage and event semantics — design

Status: design decision (owner-directed); not yet a frozen preregistration.

## 1. Motivation

V21z.2's insert-faithful run on six fresh natural repeats still failed four
frozen gates. A multiplicity probe then showed the root is at the PathLanguage
level, not the mechanism level: 29-70% of each PathLanguage's 20-mers occur >=2
times genome-wide, and four of six loci contain 3x k-mers. The V21y
mechanism assumes an aperiodic PathLanguage with unique flanks; natural exact
repeats are embedded in fine-grained redundancy that violates this assumption.

The owner-directed decision is: **tolerate the redundancy in the data
structure and algorithm, rather than filtering to only clean loci.**

## 2. Data structures

### 2.1 Occurrence index

For the frozen local PathLanguage (a bounded path window), build a hash map from
k-mer to its sorted list of PathLanguage coordinates:

```text
occ: kmer -> [pos_1, pos_2, ...]
```

Multiplicity of a coordinate is `|occ[kmer(pos)]|`. Build cost O(L); memory
O(L · m) where m is the maximum multiplicity (bounded; observed 2-3).

### 2.2 Segment decomposition

Partition the PathLanguage into maximal runs of equal multiplicity:

```text
segments: [(start, end, multiplicity), ...]
```

A segment with multiplicity 1 is a unique coordinate; multiplicity >=2 is a
repeated coordinate. O(L).

### 2.3 Occurrence-lifted placement

A read placement is no longer a bare position; it is:

```text
placement = (segment, occurrence_index, offset), occurrence_index in 1..m
```

This is the glossary-correct form: the `pathlet`/`walk` has `copy
multiplicity m`, and `placement` selects one of the m occurrences.

### 2.4 Flow multiplicity

Copy multiplicity is also a flow fact, measured on the **collapsed sequence
graph** (per distinct k-mer/edge read-traversal count), not on per-coordinate
coverage. Two identical copies collapse to one k-mer/edge; its traversal flow
is the sum over reads covering either copy, so flow(duplicated k-mer) /
flow(unique k-mer) recovers the copy number. Per-coordinate coverage is
the wrong (lifted) quantity: each copy then carries only the per-copy depth,
so the ratio is ~1 regardless of copy count.

The PathLanguage records both the sequence occurrence count and the collapsed-flow
ratio; they must agree within a frozen, depth-aware tolerance. Prototype:
5/6 natural loci round correctly at depth >=10-20; a compact locus (short
spacer) mis-rounds because close occurrences overlap within one read, an edge
case the tolerance must handle explicitly.

## 3. Algorithm: divergence disambiguation

For a read whose walk is placed against the PathLanguage, find each window where
its walk differs from the PathLanguage walk, then classify by the window's k-mer
multiplicities:

1. **Sequence variant at a unique coordinate** — the window's k-mers all have
   multiplicity 1. This is a genuine path event with one resolvable
   coordinate.

2. **Placement ambiguity** — the read's walk equals the PathLanguage walk at some
   occurrence, but the window's k-mers have multiplicity >=2. There is no
   sequence difference; it is only a multi-coordinate placement. Not a
   sequence event.

3. **Multi-coordinate variant** — the read's walk differs from every PathLanguage
   occurrence, and the window's k-mers have multiplicity >=2. A variant
   exists, but its coordinate is ambiguous across m occurrences. Reported as
   "present, multi-coordinate" (the honest data limit), not "absent".

This classification is what "tolerance" means: case 2 stops being reported as
an event, and case 3 is represented with an explicit placement domain instead
of a failed truth assignment.

## 4. Downstream effects

- The V21y max/OR phase factor now conditions on occurrence-lifted placements
  and is unchanged in spirit (one unit of mass, evaluated once, max/OR over
  compatible terms).
- Local Top-K hypotheses are defined over occurrence-lifted placements; the
  placement-network bound grows with m but stays per-molecule (no global
  Cartesian product).

## 5. Complexity

| Step | Cost | Notes |
| --- | --- | --- |
| occurrence index | O(L) build, O(L·m) memory | m bounded |
| segment decomposition | O(L) | |
| event classification | O(reads · read length) | O(1) multiplicity lookup |
| sphere flow | O(local bases) | Kirchhoff on acyclic local path |
| local Top-K | bounded by local space | space re-derived as function of m |
| global flow decomposition | out of scope | fragment-skeleton local boundary isolates it |

## 6. Re-scoping V21z.2's failures

| Failed gate | New semantics |
| --- | --- |
| matched_major_only_safe | zero *sequence* events; major-only "events" are case 2, reported as multiplicity |
| all_requested_events_observable | observability defined per occurrence-lifted placement; repeat-interior variants are case 3 (present, multi-coordinate) |
| informative convergence | both-copy truth is an occurrence-lifted hypothesis; uniqueness depends on unique flanks + coverage |
| unique resolution | the unique-replacement segment must have multiplicity 1 genome-wide for the control to be meaningful |

## 7. Freeze-before-outcome quantities

1. `max multiplicity`: maximum multiplicity the classifier may emit (from PathLanguage
   structure, not outcomes).
2. Event criterion: a sequence variant requires the window's k-mers to be
   multiplicity 1, plus a replication/quality floor.
3. Flow tolerance: the agreement tolerance between sequence multiplicity and
   flow ratio.
4. Local bounds: hypothesis space, queue, placement-network, runtime, RSS,
   re-derived as functions of m.
