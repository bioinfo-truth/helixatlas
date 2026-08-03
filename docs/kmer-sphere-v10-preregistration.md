# K-mer sphere v10 full-depth FASTQ and catalog-delta preregistration

Status: frozen on 2026-08-02 after closing the metadata-only RefSeq snapshot
and before retrieving or inspecting any catalog-delta sequence or generating
any V10 FASTQ.

## Sequential question

V10 has two separately interpreted stages. First, can the locked v8b caller
reproduce its biological gates through full-depth materialized FASTQ? Second,
does it retain scope and specificity on genuinely new eligible RefSeq genomes?

The metadata snapshot uses the v7 eligibility rule: live/latest RefSeq
assemblies assigned to *Segatella copri* (including the historical species
taxid 165179) with total length 3--5 Mb. It contains 279 eligible accessions,
zero accessions absent from the frozen 292-genome v7 panel, and 13 v7
accessions no longer in the current eligible set. No delta sequence exists to
download. The open-world endpoint is therefore preregistered as not evaluable,
not passed or failed. No substitute genome may be chosen after this result.

## Locked caller and full-depth panel

All 249 v7/v8 identity anchors, 10,553 marker occurrences and the v8b
`sparse_o8_t8_c050` caller remain immutable. The full-depth sentinel panel has
14 libraries:

- HDE04 and HDE06 representatives at 3x member + 7x background;
- both labels at 0.5x member + 9.5x background;
- both labels at 3x with 1% substitutions;
- one dual positive at 1.5x + 1.5x + 7x;
- one 10x background negative; and
- for each label, pipeline-scale eight-anchor broad, one-anchor concentrated
  and two-anchor concentrated controls.

Biological libraries materialize the exact number of 150 bp paired reads
implied by genome length and component coverage at a 350 bp insert. Mechanism
controls retain 10,000 background pairs plus targeted reads because they test
aggregation boundaries rather than coverage sensitivity.

Each library uses the V9 paired-manifest design: identical post-error reads are
counted by a materializer-side oracle and then independently parsed from gzip
FASTQ. Complete libraries, not reads or anchors, are the audit units.

## Frozen gates

The full-depth stage passes only if:

1. manifest and FASTQ pair totals agree in all 14 libraries;
2. all 249 anchor counts and calls agree for every library;
3. standard, 0.5x and high-error single-label libraries call the intended
   neighborhood without an extra label;
4. the dual library calls both labels and background calls neither;
5. both eight-anchor controls call and all one-/two-anchor controls abstain;
6. all checksums are recorded, all libraries complete and peak RSS <16 GB.

The catalog stage can pass only with at least one newly eligible accession,
frozen scope truth derived independently from signature markers, and zero
calls among independently outside genomes. With an empty registered delta its
decision is `not_evaluable`, and V10 cannot authorize an open-world claim even
if the full-depth stage passes.

## Decision

A full-depth pass validates scale and biological replay of the materialized
pipeline. Advancement to a claimed catalog-delta/open-world validation
requires a later non-empty preregistered accession delta. Thresholds,
neighborhoods and signatures cannot be changed within V10.
