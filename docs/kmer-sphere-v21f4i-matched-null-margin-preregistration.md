# V21f4i preregistration: fixed-pair matched-null edge margin

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4i_matched_null_margin_contract.json`

V21f4h found truth-favored directed-edge evidence in all three frozen positives,
but absolute replicated edges also appeared in the only no-target cell whose own
candidate generator produced two candidates. Absolute scores were not comparable
because positive and no-target used different candidate pairs. V21f4i fixes that
confound: each positive truth/competitor pair is projected unchanged onto its
matched no-target reads.

This remains a three-block mechanism experiment, not a performance estimate. No
new positive cell and no heldout genome is opened.

## Frozen matched design

For each V21f4g block, retain the V21f4h truth and fixed competitor, the positive-
derived common 120-base flanks, directed 21-mer edges, 22-mer transitions, weights,
FR orientation and insert distribution. Evaluate the same extended path pair on:

1. positive correct links;
2. positive broken links;
3. matched no-target correct links;
4. matched no-target broken links.

The no-target candidate generator is not consulted. Thus even the two structurally
empty no-target controls receive exactly the same scoring opportunity as their
positive block. Correct and broken no-target margins jointly form a conservative
null envelope.

## Frozen statistics

For truth `T` and fixed competitor `C`, retain the V21f4h weighted exclusive-edge
scores and define:

```text
raw_margin = S(T) - S(C)
normalized_margin = raw_margin / (S(T) + S(C) + 1e-12)
```

The normalized margin is primary because total coverage and exclusive-edge mass
can differ between positive and no-target. For each block:

```text
matched_null_envelope = max(abs(M_null_correct), abs(M_null_broken))
```

The global null envelope is the maximum over all six no-target arms. No grid,
threshold selection or post-hoc sign flip is allowed.

## Frozen decision rule

A same-case competitor-relative edge-ranker prototype is authorized only if all
conditions hold:

1. the three positive correct raw margins reproduce V21f4h and remain positive;
2. all 3/3 positive normalized margins are positive;
3. all 3/3 positive normalized margins exceed their matched null envelopes;
4. the minimum positive normalized margin exceeds the global null envelope;
5. the global null envelope is at most 0.05;
6. correct positive links have a larger normalized margin than broken links in at
   least 1/3 blocks;
7. fixed path hashes, candidate-fragment fairness, deterministic replay, RSS below
   2 GiB and the heldout seal pass.

A pass authorizes only a ranker prototype on these same three blocks, under a new
frozen contract. It does not authorize broader development, heldout or production.
A failure stops edge-ranker work and identifies which matched null breaks
cross-sample comparability.
