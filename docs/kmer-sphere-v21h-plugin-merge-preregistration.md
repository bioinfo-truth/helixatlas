# V21h plugin-opinion and merge-boundary preregistration

Issue: [#106](https://github.com/bioinfo-truth/helixatlas/issues/106)

## Question

Does replacing serial plugin mutation with same-snapshot opinion publication and
one order-independent merge barrier repair the V21g wide-insert reversal, or
does the remaining defect lie earlier in construction of the path-equivalence
input?

## Frozen semantic contract

The state entering a round is a `PathLanguage` representing a path equivalence
class. Every plugin evaluates the same immutable input revision and publishes
only additive constraints with evidence provenance. A single merger validates
the revision and emits a language that is a subset of, or equal to, the input.
No plugin can observe another plugin's partial result, remove prior evidence,
or create a path member. Stale opinions are rejected; an empty intersection is
reported explicitly.

The paired-link view is a contraction view. Broad fragment uncertainty may
make it uninformative and therefore leave the class unchanged, but witness
multiplicity is not an existence vote. The legacy two-factor witness union is
retained only as the mechanism under audit so that this experiment can locate
whether the interface repair alone is sufficient.

## Development design

The six previously used V21 development assemblies are evaluated with one new
technical seed in substitution, tandem-repeat, and donor-segment contexts.
Each positive and no-target cell is generated in matched gapped-narrow and
gapped-wide geometries, and each library is evaluated with correct and
deterministically broken links. Genome is the independent macro unit; cells
within a genome are not treated as independent biological replicates.

The six consumed V21g assemblies remain sealed and are explicitly excluded.
V21g results and thresholds cannot be modified by this development run.

## Primary diagnostics

For every emitted result the audit records whether the truth was accepted by
the input language, whether all plugin opinions used the same input revision,
and whether every merged output was certified as an input subset. This
separates three failure stages:

1. truth absent before paired evidence: upstream path construction failure;
2. truth present but excluded by the plugin opinion: constraint-model failure;
3. truth compatible with opinions but absent after merge: merge failure.

The architecture fixtures additionally require order invariance, rejection of
stale opinions, explicit joint conflicts, provenance retention, and exhaustive
finite-universe confirmation that no path member is created.

## Frozen gates

- all architecture invariants pass;
- wide correct-minus-broken genome-macro recovery is at least +0.05 and no
  wide context is negative;
- narrow correct-minus-broken remains at least +0.05 and no narrow context is
  negative;
- no-target H1 is at most 0.02;
- zero resource abstentions, source reuse, rank pruning, and reference
  candidates under the unchanged bounds;
- maximum caller-cell runtime is at most 10 seconds and RSS remains below
  2 GiB.

Failure is informative and must be published without threshold repair. A pass
does not reuse or reopen V21g; it only authorizes design of a new disjoint
requalification panel.
