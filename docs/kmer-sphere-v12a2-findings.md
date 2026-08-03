# K-mer sphere v12a2 empirical-data recovery findings

## Decision

The frozen exact-BioSample recovery gate did not pass:

```text
eligible HDE06 BioSamples = 0 (required: 2)
eligible outside-both BioSamples = 4 (required: 1)
public_download_authorized = false
```

This is a data-availability result, not a caller result. V12a2 opened no read
sequence and did not change the frozen HDE04/HDE06 neighborhoods.

## Retrieval reconciliation

V12a2 queried ENA by the exact NCBI BioSample accessions frozen in its
contract. The candidate set contained all five HDE06 members and 20 previously
unaudited, difficult outside-both controls. ENA reported 13 run rows; all 13
were retrieved and all 13 mapped to one of the 25 frozen candidate BioSamples.

The initial metadata probe established that ENA places NCBI `SAMN...`
accessions in `sample_accession`, while `secondary_sample_accession` contains
the corresponding `SRS...` accession. This field correction was recorded
before the full result was opened and did not change candidates or thresholds.
For paired rows, ENA `read_count` represents spots, so per-end mean read length
was computed as `base_count / (2 * read_count)`.

## Outside-both recovery

Four distinct outside-both BioSamples met every frozen criterion: paired
Illumina genomic WGS, at least 75 bases per end, at least 20x metadata-implied
coverage, and aligned FASTQ URL/size/MD5 fields.

| Assembly | Strain | Run | Per-end mean | Coverage |
| --- | --- | --- | ---: | ---: |
| `GCF_026015505.1` | Ind63-37 | `SRR22121293` | 151 bp | 55.69x |
| `GCF_026015365.1` | Ind117-32 | `SRR22121242` | 151 bp | 54.81x |
| `GCF_026015295.1` | Ind63-31 | `SRR22121294` | 151 bp | 59.24x |
| `GCF_026015675.1` | Ind63-29 | `SRR22121295` | 151 bp | 34.09x |

The first candidate in the frozen distance order, `GCF_026015505.1` /
`SRR22121293`, is retained as the outside-both control. Availability did not
alter its rank.

## HDE06 remains missing under the strict provenance rule

No exact assembly BioSample supplied eligible HDE06 WGS. Four BioSamples had
no ENA run, while the exact HDE06 BioSample for `GCF_019249655.2` had only the
already known amplicon run `SRR14522738`. Nearby genomes were not substituted
for frozen positive members.

A non-gating strain-name search found paired Illumina WGS for strains `Y7FG`
and `Y7XP` (`SRR9729124` and `SRR9729120`). Their strain, organism, submitting
institution and geographic context agree with the frozen assemblies, but the
BioSamples, collection dates and BioProjects differ. Metadata therefore cannot
establish material identity.

V12a3 separately preregisters a sequence-identity adjudication of those two
aliases against all five HDE06 assemblies, with the exact outside-both sample
as a positive identity control. Alias provenance remains explicit even if the
sequence gates pass.

## Fallback acquisition specification

If either alias fails V12a3, two new HDE06 biological units are still required.
The preferred frozen extremes are `GCF_051861805.1` (1A8_2, lowest V11 branch
occupancy) and `GCF_019249655.2` (HDE06, highest occupancy). The request is
paired Illumina 2x150 isolate WGS at at least 30x raw coverage, preferably
PCR-free, with a 300--500 bp insert and an explicit isolate/BioSample link.
Amplicon, WGA and metagenome data are not substitutes.

## Reproduction

```bash
uv run python kmer_sphere_v12a2_data_recovery.py --freeze-contract
uv run python kmer_sphere_v12a2_data_recovery.py
uv run python kmer_sphere_v12a2_data_recovery.py --from-raw
```

Artifacts:

- preregistration: `docs/kmer-sphere-v12a2-preregistration.md`;
- frozen contract: `results/kmer_sphere_v12a2_contract.json`;
- compressed ENA response: `results/kmer_sphere_v12a2_ena_raw.json.gz`;
- audit: `results/kmer_sphere_v12a2_recovery.json`;
- acquisition specification: `results/kmer_sphere_v12a2_acquisition_spec.json`;
- implementation: `kmer_sphere_v12a2_data_recovery.py`; and
- tests: `test_kmer_sphere_v12a2_data_recovery.py`.
