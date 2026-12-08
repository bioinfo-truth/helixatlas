# Registered certificate-family development patch

This is an isolated development patch, not a change to the running qualification panel. Main-workspace frozen sources are untouched. Inputs are the disclosed historical ERR14788593 windows and synthetic PE150 controls only.

## Entry and default

The patch adds `GrowthConfig.factor_registered_proofs=False`. With the flag enabled, the ordinary `verify_registered` entry constructs a `RegisteredFamily` from the already computed registration, direction, seed junctions and physical observations. The normal `integrated_window` entry supplies extension-promotion scope and the original crossing-registration context. No reference positions enter discovery.

The new file is `scripts/fragment_registered_family.py`. Four existing modules have small opt-in hooks: `fragment_growth_engine.py`, `fragment_occurrence.py`, `fragment_trunk_links.py`, `fragment_integrated_local.py`. The added test file is `tests/test_fragment_registered_family.py`. No unrelated work is included.

## Method

1. Intersect paired geometric domains with the existing requirement that at least one endpoint matches the physical owner's registered open end. Use a disjoint union of anchored-left rows and anchored-right preimages, not a scan of their full Cartesian product.
2. Build the least root-reachable potential graph with the existing immediate two-anchor junction predicate. This ignores ancestral owner collisions, so it is a conservative upper bound.
3. Use the fast path only if every physical owner has at most one potential local placement and no alternative symbolic frame. This is not selection by rank. Every possible registered rooted proof must lie inside that graph.
4. Keep every raw anchor source and every admissible pair of anchor-span groups in the factored graph. Query rooted witnesses under actual direct-placement alternatives, extension-admission scope and excluded open-crossing owners. Shared span groups avoid rechecking the same full overlap per ancestor chain. Physical IDs and quality remain separate observations.
5. Emit replayable representative `Proof` objects only to adapt existing consumers. They are not the full provenance language and are never described as unique. The complete graph, registration, orientations, junctions, geometry, post-context conditions, conditional assignments and local raw paired observations are stored in `registered_proof_language` / `extended_registered_proof_language`.

Direct certificates remain separately evaluated. An initial or extension context with multiple potential placements, a symbolic frame, unequal registration/quality within a supposedly shared sequence group, multiple independently selectable placements within that group, partially contested or partially scope-eligible copies, excessive actual placement combinations, or unavailable hop-bounded witnesses falls back to the unchanged exact kernel using the remaining operation budget. The fast attempt's spent operations are included. Budget exhaustion returns resource-unresolved, not a prefix answer or a unique call. A zero potential graph gives zero recursive evidence; it does not discard direct certificates or interpret other candidates as absent.

## Important semantic distinction

The old `verify_registered` test allows a certified parent *subset* of the requested ancestor set. It does not require the exact generating parent proof to have been certified. Consequently the new rooted language is not byte-for-byte equivalent to every old provenance superset or its first-witness ordering. This patch changes the inference mechanism, not only wall-clock performance.

The stronger concrete issue occurs after `verify_crossing_context`: an old representative chain may contain a contested ancestor even when a different, uncontroversial rooted chain exists. Keeping only the old first/minimal ancestor chain can lose an otherwise valid descendant. The new implementation retains the complete source rules and recovers witnesses without contested ancestors. The shallow historical window therefore changes from two supported molecules / minimum two paths to eleven supported molecules / minimum four paths. This change is disclosed and must receive new qualification before promotion.

## Evidence and limits

- Original default dense window: `resource_unresolved`, 17 supported / 66 candidates; the positioned-pathlet phase exhausts 300,000 operations. Shared-proof variants also exhaust their original budget.
- A preliminary unconstrained potential closure and two MDD approaches failed at 300,000. Their results remain in `closure-results.json`, `symbolic-results.json`, `symbolic-reverse-results.json`, `hybrid-results.json`, `hybrid-masked-results.json`.
- Exact-predicate pushdown plus the singleton guard completes both dense recursive invocations. The normal-entry integration retains all 44 supported physical molecules, 66 candidates, two placement explanations, minimum five conditional paths and the +115 independently supported branch. Main-window scientific fields match the independently checked external prototype exactly.
- Independent legacy depth-four replays inspect all 323 / 2,397 raw proofs. The old subset certificate filter admits 203 / 1,670 provenance sets and 20 / 36 placements. Those placement sets match the new potential graph's depth-four result. No parent-subset-only counterexample appeared in these particular prefixes; that does not prove general provenance equivalence.
- Independent exhaustive checks cover 500 paired-mask cases and 160 small AND/OR graphs with cycles and multiple physical placements (3,292 assignments). Two whole-window assignments of ERR14788593.1597957, (-93,-54) and (-92,-53), both survive an independent rooted-graph oracle; the scientific solver reports exactly those two allocation sets.
- After sealing the prototype's output, the unchanged historical Stage 4 mapper scores 42/44 supported physical molecules correctly, with 2 reference-unresolved and 0 known errors. The two-placement owner is itself reference-unresolved. Seed insert agrees. Q20 calls at +115 have C supported by five distinct paired starts and T by eight. Reference was not used to choose either placement.
- This fast path does not yet solve general multiple-rooted-placement families. It uses an explicit switch and exact fallback. It is not a genome presence caller, and the conditional minimum of five local paths is not a claim of five genomes.

Logs, sealed outputs, scientific-allocation checks and independent reference checks are retained beside this file. `registered-family.patch` is the isolated candidate for review; it has not been applied to the main workspace or the running frozen panel.

Final shared-copy guards explicitly refuse to enumerate multi-placement alternatives only once for a sequence-group head. Independent physical owners with multiple options must use the old exact path. Per-owner crossing and initial/proposed extension scope must also agree before any structural sharing is permitted.
