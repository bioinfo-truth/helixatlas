# V21m2 audit representation repair findings

Issues: [#112](https://github.com/bioinfo-truth/helixatlas/issues/112),
[#113](https://github.com/bioinfo-truth/helixatlas/issues/113)

V21m2 passed all eight frozen checks. It consumed the hashed V21m artifact and
did not rerun E0 construction or extraction.

The canonical observed provenance set and expected set were both exactly
`major:15/R2, major:9/R2`, with cardinality two. The previously reported RSS
values reconstruct byte-valued `ru_maxrss` and convert to 0.378, 0.384, and
0.391 GiB, all below the original 1 GiB gate.

All 19 V21m checks that previously passed remained true. Every component's event
rows, semantic hash, relations, joint opinions, source labels, elapsed time,
recorded RSS value, abstentions, and audit payload matched the frozen snapshot
exactly. The original V21m 19/21 failed artifact remains unchanged.

This resolves an audit representation defect only. It does not strengthen the
three-component mechanism evidence, repair V21k retrospectively, or constitute a
performance estimate. The result authorizes a separately frozen full development
replay integrating real-E0 extraction and V21l opinions at the common merge
barrier.
