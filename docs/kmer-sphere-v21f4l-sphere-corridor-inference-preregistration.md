# V21f4l preregistration: direct sphere path-space compression

## Question

Do physical read pairs directly reduce the uncertainty of an observed residual
sphere-path frontier, without reference candidates or a permutation null?

## Frozen inference

1. Normalize R1 and R2 to forward fragment orientation, discard their links, and
   construct the observed 21-mer sphere graph.
2. Fit one 340-edge depth-leading major path.
3. Keep at most 64 complete residual paths from a width-128 active graph frontier.
   This is a bounded observed frontier, not a reference strain catalogue.
4. Score edge-only conditional identity by mean non-major edge support.  H0/H1
   presence evidence remains separate, preventing longer variant blocks from
   winning identity merely by containing more correlated 21-mers.
5. For every physical pair and every active path, retain up to 32 tied placements,
   require forward order, and marginalize sequence likelihood plus the fixed normal
   insert likelihood.  Joint evidence is accumulated over all fragments through a
   major/alternate mixture with alternate fractions 0.05--0.40.
6. Compare softmax path entropy, effective path count, top posterior, and truth rank
   between edge-only and edge-plus-pair scores.  Truth is used only after inference.

No permutation, broken-link sample, source label, simulated fragment position,
realized insert, observability label, truth sequence, or reference strain candidate
enters inference.

## Process control

A deterministic two-bubble sphere contains three active residual combinations with
near-equal edge-only identity evidence.  Multiple paired fragments phase the two
bubbles.  Required behavior:

- at least three active paths;
- edge-only effective paths >=2.5;
- paired effective paths <=1.5;
- truth paired rank 1 and positive joint pair log-Bayes factor;
- using all alternate pairs gives greater truth pair evidence than one pair.

## Development pilot

Use the same three positive mechanism cells and three matched no-target cells as
V21f4j/k, at technical seed 2026081505.  Only original correct physical links are
used.  For positives, score caller-visible hash-ordered pair prefixes 1, 2, 4, 8,
and all; path proposal always uses the complete unlinked read multiset.  Source
genome is the independent block; this is a mechanistic pilot, not an accuracy
estimate.  Reserved held-out genomes remain sealed.

## Frozen gates

- all three positive truth paths occur in the bounded frontier;
- paired truth rank does not worsen versus edge-only in all three blocks;
- truth posterior increases in at least two blocks;
- effective path count decreases in at least two blocks and specifically in the
  donor / gapped-wide block;
- all-pair truth log-Bayes factor exceeds the one-pair value in at least two blocks;
- best all-pair path equals truth in at least two blocks;
- no matched no-target produces a positive pair-supported residual report;
- zero reference candidates, deterministic output, <=64 active paths, <=250,000
  expanded states, and <=2 GiB peak RSS.

A full pass authorizes a separately frozen expansion to H0-identifiable cells and
an incremental corridor-aware beam search.  Failure localizes the next change to
frontier coverage, pair likelihood, or mixture assignment; no permutation fallback
is authorized by this contract.
