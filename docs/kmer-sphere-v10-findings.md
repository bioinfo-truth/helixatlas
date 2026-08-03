# K-mer sphere v10 full-depth FASTQ and catalog-delta findings

## Executive conclusion

V10 produced two distinct conclusions:

1. the full-depth materialized FASTQ sentinel stage passed every frozen gate;
2. the fresh catalog-delta stage was not evaluable because the preregistered
   current RefSeq delta contained zero newly eligible genomes.

The project may reuse the validated full-depth pipeline when a future
non-empty accession delta appears. It may not claim open-world validation from
V10, and `advance_to_open_world_claim=false`.

## Metadata-first catalog freeze

Before retrieving or inspecting any new sequence, V10 downloaded and
checksum-locked the current NCBI RefSeq bacterial assembly summary. Applying
the v7 eligibility rule—*Segatella copri* or historical species taxid 165179,
latest RefSeq version, genome length 3--5 Mb—returned 279 current accessions.

All 279 were already present in the frozen 292-genome v7 panel. Thirteen v7
accessions were no longer in the current eligible set. Therefore:

- fresh eligible accessions: 0;
- delta sequences downloaded: 0;
- independent scope assignments: 0; and
- open-world sensitivity/specificity: not evaluable.

This empty result is scientifically informative: replacing it with convenient
older genomes would destroy the temporal holdout. The raw assembly-summary
snapshot is rebuild input and is represented in the committed manifest by its
SHA-256 checksum and 279 frozen metadata rows.

## Full-depth paired FASTQ audit

Eight biological libraries materialized 943,501 paired reads at approximately
10x total coverage. The panel contained HDE04 and HDE06 at 0.5x, 3x and 3x
with 1% substitutions, one dual-positive library and one background-only
library. Six pipeline-scale aggregation controls were added separately.

Every biological library returned exactly its expected labels:

- HDE04 and HDE06 0.5x: both single-label calls;
- HDE04 and HDE06 standard 3x: both single-label calls;
- HDE04 and HDE06 high-error 3x: both single-label calls;
- dual 1.5x + 1.5x: both labels; and
- 10x background: no label.

Across all 14 libraries, the manifest oracle and gzip FASTQ path agreed on all
3,486 library-by-anchor counts, all pair totals and all calls. Both eight-
anchor sparse-band controls called, while all four one-/two-anchor high-mass
controls abstained. The run took 163.2 seconds with 0.30 GB peak RSS.

## Interpretation

Combined with V9, this shows that FASTQ materialization remains exact at
biologically meaningful depth and that `sparse_o8_t8_c050` retains its expected
low-abundance, high-error, dual-positive and specificity behavior on frozen
sentinels. The main unresolved risk has moved beyond implementation and depth.

What remains unresolved is temporal biological generalization. V10 contains
no new eligible accession, so it neither confirms nor falsifies behavior on a
future close neighbor. The next catalog audit should be triggered only when a
metadata-only snapshot produces a non-empty preregistered delta. In parallel,
real empirical FASTQ with indels and quality-dependent errors can be evaluated
as a separate validation axis.

## Artifacts

- Preregistration: `docs/kmer-sphere-v10-preregistration.md`
- Catalog manifest: `results/kmer_sphere_v10_catalog_manifest.json`
- Frozen library panel: `results/kmer_sphere_v10_panel.json`
- Validation result: `results/kmer_sphere_v10_validation.json`
- Figure: `results/kmer_sphere_v10_summary.png`
- Implementation: `kmer_sphere_v10_validation.py`
- Tests: `test_kmer_sphere_v10_validation.py`

Generated FASTQ/manifests occupy about 196 MB under ignored `data/v10/`; their
individual checksums are retained in the validation artifact.
