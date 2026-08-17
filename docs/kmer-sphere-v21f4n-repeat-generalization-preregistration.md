# V21f4n preregistration: multi-locus repeat-state generalization

Issue: https://github.com/bioinfo-truth/helixatlas/issues/52

## Question

Does the frozen V21f4m repeat-state logic generalize beyond one favorable tandem
cell, and does it preserve uncertainty when repeat copy number or internal path is
not identifiable?

## Independent units and split

Four V21b development genomes are used; V21b reserved-heldout remains sealed.
`GCF_009493705.1` and `GCF_019249765.2` form the development block;
`GCF_051861795.1` and `GCF_949820605.1` form a locked internal-validation block.
Two new loci per genome are frozen away from all prior V21b loci. The inferential
unit is source genome by locus. Factor cells and seeds are nested technical
observations and are never counted as independent genomes.

## Screening design

Each genome/locus receives twelve balanced conditions and two technical seeds.
The twelve-run screen balances:

- repeat copies 3, 5, and 8;
- perfect versus one-interruption topology;
- alternate depth 0.5x versus 2x;
- overlapping insert 220 versus gapped insert 420;
- constant Q27 versus a cycle-shaped Q35-to-Q20 profile.

The full 3x2x2x2x2 factorial is not run. Main effects are interpretable, while
some interactions remain aliased and are reported only descriptively. Sixty-four
matched no-target cells balance genome, locus, geometry, quality, and seed.

Every alternate replaces a fixed 80-bp local interval with `motif * copies` plus
frozen source filler, preserving entrance-to-exit length. Motif lengths are 6 and
10 bases for the two loci. One-interruption cells change one base in the middle
repeat copy. This tests repeat-state inference, not arbitrary variable-length
corridor search.

## Frozen inference

- Keep V21f4m event k=21, minimum two independent fragments, error-tail
  log-surprisal 6.0, copy range 2--10, flow overdispersion 0.25, and 95% credible
  mass.
- Before event voting, collapse read pairs with identical R1, R2, Q1, and Q2 into
  one conservative molecule family. This is the only new inference component.
- Use a fixed width-128, at-most-64-path observed sphere corridor with zero
  reference candidates and presence before identity.
- Evaluate truth only after inference. Exact recovery and truth-class coverage are
  conditioned on complete truth-edge observability; natural-sampling coverage is
  reported separately.

## Controls

Deterministic controls cover singleton errors, replicated true events, exact
duplicate-family errors, high/low-flow copy states, and a two-member theoretical
equivalence class. A duplicate family must contribute one effective molecule.

## Frozen gates

For both development and internal-validation blocks separately:

- no-target repeat-state report rate <=2%;
- truth-class coverage >=95% among completely observable cells, with at least one
  completely observable genome/locus unit;
- singleton errors rejected >=99%;
- replicated true events retained >=90%;
- exact duplicate-family errors rejected 100%;
- perfect-repeat copy credible-set coverage >=90% among flow-identifiable cells;
- median copy credible-set width at 2x no greater than at 0.5x when both are
  identifiable;
- no theoretical non-identifiability control becomes a singleton class.

Output must be deterministic, use zero reference candidates, keep reserved-heldout
sealed, and remain below 2 GiB peak RSS. Failure freezes the observed boundary and
does not authorize validation tuning or V21g.
