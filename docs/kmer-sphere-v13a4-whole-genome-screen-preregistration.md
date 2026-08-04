# K-mer sphere V13a4 whole-genome read-screen preregistration

Status: frozen on 2026-08-04 before reading sequence from any of the 103 public
runs unresolved by exact BioSample or unique strain-to-assembly linkage.

## Question

Do any remaining paired Illumina WGS runs independently resemble the frozen V7
HDE06 whole-genome neighborhood strongly enough to justify a full-file identity
audit? This is a candidate screen, not a caller test and not identity evidence.

## Frozen screen

- Candidate universe: all 103 run accessions frozen by V13a3.
- References: all 292 V7 assemblies, including all five HDE06 members.
- Data: the first 50,000 synchronized read pairs from each ENA R1/R2 file;
  at least 49,000 pairs and zero sampled pair-ID mismatches are required.
- Representation: canonical 21-mers transformed with the frozen V7 hash;
  coverage of each reference's frozen 4,096-element bottom sketch is measured.
- HDE06 screen-positive: best HDE06 sketch coverage at least 0.50, the globally
  best reference belongs to HDE06, and its coverage exceeds the best non-HDE06
  reference by at least 0.02.

The screen stores URL/byte/MD5 provenance, sampled-pair count, first/last pair
IDs and a SHA256 over sampled IDs and sequences. It does not use V8 markers,
branch-band diagnostics or `sparse_o8_t8_c050`.

## Follow-up and stopping

Bulk FASTQ identity audit is authorized only if at least three screen-positive
BioSamples span at least two studies. They must subsequently pass full ENA file
integrity/pair reconciliation and the separately frozen V12a3-style containment,
next-best-margin and 100-bin breadth audit before counting as HDE06 units.

If the screen yields fewer than three units or fewer than two studies, no bulk
FASTQ is downloaded. V13b remains blocked and the minimum defensible action is
prospective sequencing of three independently sourced HDE06 isolates across at
least two batches/studies. Technical replicates, caller-based labels and post-hoc
threshold relaxation are prohibited.
