# V21j resolution-first, late-bound paired-link preregistration

## Question

Can the sphere carrier represent local path ambiguity as a compact,
coordinate-aware equivalence class, allow unpaired read observations to improve
its local resolution first, and then use paired-link opinions only to refine the
remaining block combinations?

V21j is a revealed mechanism audit. It is not outcome-blind, held out, or an
independent accuracy estimate. The source genome remains the experimental unit;
technical read replicates do not increase the independent sample count.

## Frozen representation and merge contract

1. A lifted state is `(relative_position, k-mer)`. Position is inferred from
   ordered read-walk offsets supported by unique major-context k-mers. No read is
   aligned to a candidate strain panel.
2. Unpaired mates contribute observed lifted nodes and edges before mate identity
   is exposed. Maximal non-branching observed runs form `observed blocks`.
3. A missing 8--21-edge interval may be represented by one unresolved transition
   class only when its exact sphere path multiplicity is at most four and at least
   one theoretical route contains an unobserved edge. A complete path may use at
   most one such transition. Its interior is carrier uncertainty, never evidence.
4. Replicated local factor edges define the input path equivalence class `E0`.
5. Each event-bearing pair independently publishes a block/pathlet relation and a
   permitted fragment-gap interval over the same frozen `E0`. The opinion cannot
   add a node, edge, transition, factor, or path member.
6. The merger computes one common refinement. It requires at least two relevant
   links and at least 80% of them, permits no sequential destructive filtering,
   and returns a subset of `E0`.
7. Complete paths remain implicit during inference; only a final requested
   witness may be streamed.

## Targeted panel fixed before the V21j outcome is run

Positive bridge mechanisms:

- `GCF_019249765.2 / donor_segment / gapped_wide`
- `GCF_032450655.1 / tandem_repeat / gapped_narrow`
- `GCF_051861795.1 / substitution / gapped_wide`

Matched boundaries:

- the existing 50-edge artifact cell
  `GCF_949820605.1 / substitution / gapped_narrow`;
- the four accession-matched no-target cells corresponding to the positive
  mechanism audit;
- the four V21i5 cells whose correct or broken arm previously exhausted the
  symbolic paired-filter resource bound.

Selection is deliberately mechanism-informed from prior V21i4--V21i6 results.
No claim of generalization will be made from this panel.

## Frozen pass gates

- all 3 positive mechanisms have a non-empty local `E0` and retain the truth
  under correct late-bound pair opinions;
- the 50-edge artifact remains outside `E0`;
- all matched no-target cells emit no accepted local factor;
- all 4 prior resource-failure units finish without resource abstention in both
  evaluated arms;
- broken links never recover more truth-positive units than correct links;
- the merged result is certified as a subset of the pair-independent `E0`;
- maximum stored lifted states plus observed edges plus transition classes stays
  below the prior 47,153 transient-state peak;
- each evaluated arm finishes within 10 seconds on the development machine;
- all pre-existing unit and regression tests pass.

## Stopping rule

After implementation-level fixtures pass, run the fixed targeted panel once and
publish the result unchanged. If a gate fails, report the boundary and retain the
V21i3 caller baseline; do not tune thresholds or replace target cells in this
iteration.
