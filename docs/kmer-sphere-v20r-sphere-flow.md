# V20R lossless oriented sphere-flow layer

V20R is the observation boundary underneath future local-branch callers. It converts each paired FASTQ occurrence into an exact, ordered record whose sequence is also described as an oriented walk through an implicit de Bruijn-like k-mer sphere. Nothing in this layer calls a strain or compresses reads into marker evidence.

## Coordinates and files

For `k=31`, a node is a 62-bit oriented k-mer code. An edge is the 64-bit code of the observed 32-mer that shifts from one node to the next. Reverse complements are intentionally different. Any non-uppercase-ACGT symbol is preserved exactly but terminates the current walk.

An observation store contains:

- `manifest.json`: schema, source checksums, declared pair constraints, record count, payload checksum, and a semantic digest;
- `observations.jsonl.gz`: deterministic, ordered, reversible paired records.

A derived flow directory contains sorted `uint64` node IDs/counts, edge IDs/counts, and an `N x 4` pair-link matrix holding the first/last oriented node for R1 and R2. `UINT64_MAX` means that a mate has no valid k-mer. Only observed coordinates are persisted; the `4^k` universe is never allocated.

The manifest schemas are [observation v1](schemas/helixatlas-sphere-observations-v1.schema.json) and [flow v1](schemas/helixatlas-sphere-flow-v1.schema.json). Python imports are versioned through `helixatlas_sphere.__version__`; incompatible major store versions fail closed.

## CLI

The research layer is deliberately separate from the frozen V19 production entry point:

```bash
uv run python -m helixatlas_sphere.cli encode \
  --r1 reads_R1.fastq.gz --r2 reads_R2.fastq.gz \
  --output data/v20r/example.store --k 31 \
  --library-orientation FR --insert-min 180 --insert-max 420

uv run python -m helixatlas_sphere.cli validate --store data/v20r/example.store

uv run python -m helixatlas_sphere.cli decode \
  --store data/v20r/example.store \
  --r1 data/v20r/decoded_R1.fastq.gz --r2 data/v20r/decoded_R2.fastq.gz

uv run python -m helixatlas_sphere.cli build-flow \
  --store data/v20r/example.store --output data/v20r/example.flow

uv run python -m helixatlas_sphere.cli validate-flow \
  --flow data/v20r/example.flow --store data/v20r/example.store
```

Every output target must not already exist. Encoding and indexing build in a temporary sibling directory and publish only after all checksums and the complete manifest exist. Validation recomputes the payload hash, record semantics, walk coordinates, pair identity, sortedness, shapes, and aggregate counts.

## API boundary

`encode_fastq`, `validate_store`, `iter_observations`, `decode_store`, `build_flow`, and `validate_flow` are the public V20R API. Stores preserve original header, sequence case/IUPAC symbols, plus line, quality, order, duplicates, mate identity, and declared pair constraints. Insert size and library orientation remain `unknown` unless supplied by the caller; FASTQ alone does not justify inferring them.

The pair-link matrix is a navigation hint, not a reconstruction source. A downstream solver must return to the ordered observations for qualities, internal ambiguous segments, and complete paths. A low-dimensional visualization may be derived later, but it is never a canonical coordinate or a basis for a biological call.

## Scientific boundary

Shared paths are expected when strains are similar. Their density is useful background, but it does not prove either strain. A later caller must test branch-local paths and the flow before/after a branch, with explicit error and null models. V20R only establishes that such evidence has not been destroyed by representation.
