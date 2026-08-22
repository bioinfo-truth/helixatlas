# V21m2 audit representation repair preregistration

Issues: [#112](https://github.com/bioinfo-truth/helixatlas/issues/112),
[#113](https://github.com/bioinfo-truth/helixatlas/issues/113)

## Scope

V21m2 is a paired re-evaluation of the already published V21m artifact. It does
not rerun E0 construction or bubble extraction. The artifact is the unit, and
all biological/path outputs are immutable.

Exactly two representation corrections are authorized:

1. supporting-read provenance is an unordered scientific quantity and must be
   compared as an exact canonical set;
2. reconstruct raw `ru_maxrss` from the recorded V21m value and apply the
   repository's established platform-aware conversion: byte-valued values are
   divided by `1024**3`, KiB-valued values by `1024**2`.

## Frozen invariants

- V21m must remain failed only on `exact_false_source_provenance` and `rss`;
- all 19 previously passing checks must remain true;
- V21m contract and result hashes must match the V21m2 contract;
- every component's semantic hash, event rows, relation counts, joint opinions,
  source labels, elapsed time, raw recorded RSS value, abstentions, and audit
  payload remain unchanged;
- provenance must equal exactly `major:9/R2` and `major:15/R2` as a set;
- corrected maximum RSS must be at most the original 1 GiB threshold.

## Stopping rule

Run once and publish separately. Any failure or any change outside the two
authorized representations stops for discussion. A complete pass closes #112
and #113 and authorizes opening the full development replay issue, without
rewriting V21m or reinterpreting V21k.
