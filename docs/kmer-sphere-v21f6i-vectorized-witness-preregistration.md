# V21f6i preregistration: exact vectorized paired-witness inference

Issue: [#35](https://github.com/bioinfo-truth/helixatlas/issues/35)

V21f6h passed all biological, false-positive, reference-independence, and
resource-abstention gates, but its slowest cell took 36.62 seconds. Profiling on
that now-disclosed development seed showed that repeated generic Python scoring
of two-factor placement products accounted for 32.43 seconds in a representative
cell. An exact vectorized implementation reduced that disclosed cell's joint
inference to 0.53 seconds. A brute-force 4^5-path test locks identical optimal
equivalence membership and marginals.

This frozen run uses the previously unopened development technical seed
2026081512. The six V21b development genomes, three contexts, PE150, 360 bp
`120:480` path, 10x dominant plus 4x alternate depth, error rate 0.002,
`gapped_narrow` insert 420 +/- 15 bp, two-strain/no-target samples, and
correct/broken arms are unchanged. The six V21g reserved genomes remain sealed.

The caller and every gate are identical to V21f6h. The sole execution change is
exact vectorized scoring of all placement states for a two-factor component,
followed by vectorized marginal construction. Every state is retained subject
to the same 2.0 log-weight window and resource bounds; no rank pruning,
approximation, threshold change, evidence change, or maximal-extension
enumeration is introduced.

All V21f6h gates remain conjunctive, including correct recovery >=0.10,
correct-minus-broken >=0.05, no negative context, no-target <=0.02, zero unsafe
events, maximum cell runtime <=10 seconds, RSS <=2 GiB, and the frozen short
non-regression endpoints. Pass authorizes a separately frozen V21g heldout run;
failure is retained without repair.
