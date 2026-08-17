# V21f4j preregistration: residual sphere-path pursuit

## Question

Can the observed k-mer sphere support an alternate-path presence decision without
enumerating reference strains?  V21f4j tests the smallest nested explanation:

- H0: one depth-leading entrance-to-exit path plus base-calling error;
- H1: H0 plus one connected residual entrance-to-exit path.

This is a three-block development pilot, not a performance estimate.  The reserved
held-out genomes remain sealed.

## Frozen algorithm

The caller receives paired reads, a 20-base entrance, and a 20-base exit.  It does
not receive truth, a candidate list, source labels, simulated fragment positions,
or the observability annotation.

1. Build the orientation-complete 21-mer sphere graph and deduplicate each edge's
   support by fragment identity.
2. Use a width-128 bounded search to find one 340-edge, depth-leading major path.
3. Search the same graph once more.  Major-path edges are free connectors;
   non-major edges supported by at least two fragments receive residual reward;
   singleton edges receive a fixed 0.25 penalty.
4. Compare fragments supporting replicated added-path-specific edges with fragments
   supporting major-specific edges.  Under H0, a fixed alternative transition has
   probability `mean base error / 3`, bounded to `[1e-6, 0.05]`.  H1 fits the
   observed residual fraction.
5. Subtract `log(1 + 3 * 340)` for every disconnected added-path-specific block.
   Add H1 only when net gain is non-negative and at least two independent residual
   fragments remain after excluding fragments supporting both paths.

Search work is reported as expanded graph states.  Reference candidate count must
be zero.  No parameter grid or outcome-dependent tuning is allowed.

## Frozen pilot

Use the three V21f4g mechanism cases and their matched no-target controls at
technical seed 2026081505:

- substitution / abutting;
- tandem repeat / gapped narrow;
- donor segment / gapped wide.

Run both correct pairs and the existing rotated-R2 broken-link control.  Candidate
truth sequences are used only after inference to score exact recovery and edge
recall.

## Gates

- all three correct positive runs produce a distinct residual path;
- at least two of three correct positive runs add H1;
- no correct matched no-target run adds H1;
- positive net gain exceeds its correct matched null in all three blocks;
- at least two correct positive added paths exactly equal benchmark truth;
- correct links exceed broken-link net gain in at least two blocks;
- every run reports zero reference candidates and deterministic output;
- no run expands more than 250,000 graph states or exceeds 2 GiB peak RSS.

A pass authorizes a broader development-panel validation under a new contract.  A
failure localizes the next change to graph search, residual event attribution, or
the H0/H1 stopping rule; it does not authorize opening held-out data.
