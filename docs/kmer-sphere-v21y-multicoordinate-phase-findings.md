# V21y multi-coordinate fragment phase quotient findings

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/125>

## Decision

The placement-conditioned molecule-level disjunctive factor is retained. After
one transparent carrier-boundary fixture amendment, all 25 frozen development,
safety, regression, and resource gates passed. This is a controlled repeat
representation audit, not production or general copy-number qualification.

## Defect and repair

The original V21v implementation divided one molecule's unit phase mass among
its coordinate constraints, then published each constraint as an independent
binary relation. In the minimal two-copy repeat, the two mutually exclusive
relations each carried 0.5. A hypothesis selecting both repeat-copy alternatives
therefore accumulated 1.0 and outranked the supported one-copy hypothesis at
0.5. Total mass was bounded, but the representation still rewarded the number
of compatible coordinate descriptions.

V21y replaces those relations with one sparse disjunctive factor per physical
molecule. Every term conditions jointly on the two existing endpoint placement
variables and the two lifted event alternatives. During local Top-K inference,
the existing per-molecule placement group selects one endpoint interpretation;
the factor scores one unit if any compatible term is satisfied and never scores
more when several terms are satisfied. Insert geometry remains an independent
upstream opinion and is not rescored.

The partial-state factor bound asks only whether any term remains compatible,
so it is admissible for lazy Top-K. Terms are indexed inside the molecule's
local placement group; interpretations are not multiplied across molecules or
theoretical strains.

## Actual-read results

Three independent seeded repeat contexts and two nested technical layouts
produced six matched blocks and 48 randomized arms through the real
V21t→V21u→V21v data flow.

- One asymmetric multi-coordinate molecule produced one factor with two terms.
  The supported-one-copy and both-copy explanations tied in all 6/6 blocks;
  conjunction no longer gained extra phase mass.
- With flat insert geometry, copy-1, copy-2, and both-copy explanations tied in
  all 6/6 blocks. The symmetric repeat was not falsely resolved.
- Two independent molecules repeating the same copy-1-favoring information
  increased evidence but retained two best explanations in 6/6 blocks.
- Two independent molecules with unique mates on opposite sides of the repeat
  favored opposite placement interpretations. Their intersection made the
  both-copy truth uniquely rank 1 in 6/6 blocks, with competitor margin
  `log(20)=2.995732` from the insert artifact floor.
- Removing pairing from those exact reads produced zero phase factors and left
  three best explanations; all phased/unlinked read and quality multisets were
  exact matches.
- In the unique-coordinate control, the phased-minus-unlinked truth margin gain
  remained exactly +1.0 in 6/6 blocks.
- All six matched-major-only arms produced zero alternate events. Three
  equal-conflict source controls retained multiple best explanations.

The accepted replay used path interval 100:540. The initial engineering interval
120:540 clipped only the jitter-5 copy-1 placement and introduced an artificial
6.93 anchor asymmetry; the preregistration records that fixture amendment.

## Invariants and resources

Every informative physical molecule published exactly one factor, maximum
per-molecule phase mass was 1.0, and every factor was evaluated exactly once.
The candidate carrier was unchanged; read sequence, base quality, cover growth,
and insert geometry were not rescored. No global hypothesis or placement product
was materialized.

The largest local event space was 16 combinations, maximum placement-network
assignment count was four, maximum priority queue size was 11, maximum arm time
was 0.0027 seconds, and peak RSS was 0.283 GiB. Full live replays preserved V21w
margin gains at exactly +1/+4 and V21x's exact 72 rescued / 24 deliberately
unrescued boundary.

## Roadmap meaning

V21y closes the first multi-coordinate quotient defect: a physical molecule is
now one soft opinion over mutually exclusive placement interpretations, not a
bag of additive coordinate votes. Repeated observations only resolve the local
quotient when distinct molecules contribute genuinely different placement
information.

The next boundary is scaling this hyperfactor representation beyond two-copy
controlled repeats: audit larger repeat families and mixed event domains with
message caching, while preserving the same max/OR result and local-state bounds.
Only after that should the representation feed a production-facing caller.
