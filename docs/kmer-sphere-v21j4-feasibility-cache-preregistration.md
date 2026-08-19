# V21j4 canonical feasibility-cache preregistration

## Question

Can canonical requirement-map feasibility results be shared within each local
factor so that V21j3 membership is unchanged while cumulative DAG traversal work
falls below the frozen 200,000-state limit?

V21j4 is an outcome-informed computational-equivalence remediation. It is not a
new accuracy experiment or independent validation. The source genome remains
the biological unit; the 72 development cells and 144 correct/broken arms are
paired repeated measurements. Reserved heldout accessions remain sealed.

## Frozen change

Within one factor refinement, use the canonical tuple of coordinate-specific
required edges as a cache key. The first query runs the existing factor-mask,
bridge-aware coordinate-DAG feasibility traversal; later identical queries reuse
that Boolean result.

The cache:

- is created independently for each factor and arm;
- stores only a Boolean feasibility result;
- cannot create or remove a requirement, opinion, node, edge, transition, or
  path member;
- does not cross cells, genomes, factors, or correct/broken arms;
- changes no evidence threshold, bridge rule, null allowance, or merge rule.

No suffix heuristic, approximate key, eviction, rank pruning, candidate reference,
or outcome-dependent early exit is allowed in this iteration.

## Frozen panel and controls

Replay the exact V21j3 development contract: six source genomes, three contexts,
two geometries, two sample types, the inherited technical seed, and the frozen
within-cell correct versus half-rotated-R2 control.

## Gates

- every arm matches V21j3 for local H1, E0 truth membership, paired-opinion
  counts, opinion membership, output factor count, paired status, truth after
  pairing, recovery, resource status, subset certification, and carrier
  immutability;
- every V21j3 functional and safety summary remains unchanged;
- at least one compatibility query is served from the cache;
- maximum cumulative visited pair-filter states is at most 200,000;
- maximum stored state remains at most 47,152, runtime at most 10 seconds, and
  RSS below 2 GiB;
- zero resource abstention, path materialization, rank pruning, reference
  candidates, source reuse, or heldout access.

## Stopping rule

Run the full panel once and publish the result without changing the cache key,
panel, thresholds, or gates. A pass resolves the V21j3 computational boundary; a
failure retains V21i3 and records whether exact-key reuse was insufficient.
