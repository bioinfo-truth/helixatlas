# V21l joint sphere-bubble inference findings

Issue: [#111](https://github.com/bioinfo-truth/helixatlas/issues/111)

## Result

The frozen seven-case targeted mechanism panel passed every gate. This is a
development mechanism result, not a prospective performance estimate or a
repair of the failed V21k qualification.

| Case | Standalone evidence | Joint relation evidence | Decision |
|---|---:|---:|---|
| V21k *K. pneumoniae* false bubble | -4.970 | -2.970, ineligible single event | unresolved; no H1 |
| V21k *S. enterica* false bubble | -4.788 | -2.788, ineligible single event | unresolved; no H1 |
| evidence-matched true single SNP | -4.970 | none | unresolved; no H1 |
| three molecule-linked bubbles | -4.970 each | +14.221 | biological path |
| two distant pair-linked bubbles | -4.970 each | +6.561 | biological path |
| three unlinked matched bubbles | -4.970 each | none | unresolved; no H1 |
| one Q10 bubble | -12.566 | none | error |

The sign is log evidence for a minor biological path relative to independent
sequencing errors, including the frozen path prior. Decisions require an
absolute five-log-unit margin.

## Interpretation

Quality and path structure answer different parts of one inference problem.
Base quality determines how plausible an error explanation is. Repeated
path-linked bubbles determine whether a shared minor-abundance explanation is
more economical than independent errors. A single Q27 7:2 bubble is locally
non-identifiable: the matched true-SNP and known-error fixtures therefore receive
the same unresolved decision. This is the intended boundary, not a miss.

Pooling is permitted only inside an explicit upstream sphere/path relation.
Consequently, three identical-strength but unlinked bubbles cannot manufacture
a strain call. Shared source molecules can link nearby events, while paired
reads can link distant already-observed events. Paired links never create an
event or a path.

## Architectural consequence

`sphere_joint_denoise` is a non-destructive opinion producer for the common
merge barrier:

- input: observed bubble events plus explicit path relations;
- output: error, unresolved, or biological-path opinions and a subset of
  presence-supported relations;
- invariants: unresolved evidence is preserved, no path is created, no
  reference candidate is enumerated, and no rank pruning is used.

Thus denoise should not run as a destructive preprocessing stage. It contributes
a quality likelihood to the same equivalence-class refinement in which local
read continuity and later paired-link opinions contribute linkage.

## Boundary and next step

The component fixtures are outcome-informed and synthetic. They prove the joint
decision mechanism, but not that real E0 bubbles and sphere relations are
extracted correctly. The next experiment should audit extraction from frozen
real V21k read evidence: collapse correlated k-mer edges into one biological
event, preserve independent molecule provenance and Phred values, and emit
relations from local ordered-read continuity before adding paired links. Only
after that audit should the plugin enter a full development replay; a new
genome-disjoint panel is still required for qualification.
