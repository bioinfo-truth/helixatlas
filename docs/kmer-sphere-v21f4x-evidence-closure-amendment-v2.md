# V21f4x contract amendment v2

After the first frozen run had already failed both minimum-observability gates,
two implementation semantics were corrected without changing loci, cells,
seeds, thresholds, endpoints, or gates:

1. evidence-progress retention keys now keep the full per-trace progress vector
   instead of its sum, so `(mate1=1, mate2=0)` cannot collapse with
   `(mate1=0, mate2=1)` at the same sphere node;
2. an empty evidence-class set is reported as
   `no_replicated_event_evidence` rather than being vacuously described as a
   closed multi-explanation.

The exact product-automaton calculation used for fresh confirmation already kept
the full progress vector.  Therefore the first correction affects only the
diagnostic ranked frontier, and the second affects status naming for empty-event
cells.  Neither can improve the failed observability counts or create a unique
identity.  The unchanged frozen panel is replayed only to bind results to the
corrected source hashes; the original failure decision is retained.
