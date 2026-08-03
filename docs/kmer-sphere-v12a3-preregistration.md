# K-mer sphere v12a3 strain-alias identity adjudication preregistration

Status: identity thresholds and panel frozen on 2026-08-03 after metadata-only
candidate discovery and before downloading or inspecting any V12a3 sequence.
After transfer began, but before any sequence was opened, the ENA spot-count
semantics were clarified and the already stated total-record check was made an
explicit exact-count gate. Candidate runs, assemblies, sample size, identity
thresholds and decision logic were unchanged.

## Rationale

V12a2 confirmed four exact-BioSample outside-both WGS controls but still found
no exact-BioSample HDE06 WGS. A non-gating ENA strain-name search then found
paired Illumina WGS for `Y7FG` and `Y7XP` under different BioSamples:

- `SRR9729124`, `SAMN12328921`, strain `Y7FG`;
- `SRR9729120`, `SAMN12328920`, strain `Y7XP`.

The frozen assemblies use `SAMN12329126` and `SAMN12329125`, respectively.
The pairs share strain name, organism, submitting institution and geographic
context, but their collection dates and BioProjects differ. Metadata alone is
therefore insufficient to call them the same biological material.

V12a3 downloads these two alias runs only to adjudicate sequence identity. It
also downloads the first eligible V12a2 outside-both run, `SRR22121293`, whose
BioSample exactly matches `GCF_026015505.1`.

## Frozen inputs

FASTQ URLs, sizes and MD5 checksums come from the frozen ENA metadata records.
The comparison panel contains all five HDE06 assemblies plus the exact
outside-both assembly. Assembly accessions and membership remain frozen from
v7; no sequence outcome may add or remove a comparator.

## Deterministic sequence sample

Each paired run is streamed completely after MD5 verification. A maximum of
50,000 pairs is retained at a fixed stride derived from the ENA read count so
the sample spans the run rather than only its beginning. R1/R2 identifiers and
total record counts are checked while streaming.

For paired ENA rows, `read_count` denotes spots, so one reported count equals
one R1/R2 pair. This field-semantics correction was recorded before sequence
inspection and does not alter the frozen sample size or identity gates.

Canonical 21-mers are computed from sampled reads and each comparison assembly.
For every run, the primary response is the fraction of sampled read 21-mers
present in each assembly. A 100-bin target-assembly diagnostic additionally
tests whether exact target markers are observed across the assembly rather
than at one locus.

## Frozen identity gates

Each of the three run/assembly pairs passes only if:

- all FASTQ and assembly inputs are present and FASTQ MD5 values match ENA;
- R1/R2 records remain paired, their pair count equals the ENA spot count,
  and at least 49,000 deterministic pairs are sampled;
- the declared target assembly has the highest 21-mer match fraction among
  all six assemblies;
- target 21-mer match fraction is at least 0.80;
- target exceeds the second-best assembly by at least 0.02; and
- at least 95 of 100 assembly bins contain sampled-read support.

The alias HDE06 stratum is recovered only if both `Y7FG` and `Y7XP` pass. The
outside-both stratum is recovered only if `SRR22121293` passes against its
exact assembly. V12b data readiness requires all three.

These gates test sequence identity and breadth, not the frozen neighborhood
caller. V12a3 cannot authorize strain-level, caller-performance or open-world
claims.

## Interpretation boundary

Passing means the public alias reads are sequence-compatible with the frozen
assembly strongly enough to serve as empirical material for a preregistered
caller test. It does not erase the distinct BioSample records or prove that
the cultures were physically identical. The V12b report must retain
`strain_alias` as a provenance stratum.
