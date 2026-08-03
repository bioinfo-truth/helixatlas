# K-mer sphere v12a3 strain-alias identity findings

## Decision

All three frozen identity pairs passed:

```text
hde06_alias_stratum_recovered = true
outside_both_stratum_recovered = true
v12b_empirical_panel_recovered = true
advance_to_caller_validation = true
advance_to_open_world_claim = false
```

V12a3 therefore recovers the two missing HDE06 empirical read units under an
explicit `strain_alias` provenance stratum, and confirms the exact-BioSample
outside-both control. This authorizes construction of the consolidated V12b
empirical caller panel. It does not authorize a caller-performance or
open-world claim by itself.

## Frozen identity results

| Strain / run | Provenance | Target assembly | Target 21-mer match | Next best | Margin | Breadth |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Y7FG / `SRR9729124` | strain alias | `GCF_016803185.1` | 0.9010 | 0.4641 | 0.4369 | 100/100 bins |
| Y7XP / `SRR9729120` | strain alias | `GCF_016803255.1` | 0.8975 | 0.4595 | 0.4380 | 100/100 bins |
| Ind63-37 / `SRR22121293` | exact BioSample | `GCF_026015505.1` | 0.8725 | 0.1383 | 0.7342 | 100/100 bins |

Each run used 50,000 deterministically spaced pairs. The full FASTQ streams
contained exactly 11,590,873, 11,973,188 and 717,294 pairs, respectively,
matching the ENA spot counts. All pair identifiers, file sizes and MD5 values
were exact.

The alias results are much stronger than a generic neighborhood match. Y7FG
and Y7XP each matched its declared assembly at about 0.90, while the nearest
other frozen assembly matched at about 0.46. Their observed margins exceed the
frozen 0.02 gate by more than twenty-fold, and support spans every assembly
bin. This is consistent with the public read sets being appropriate empirical
material for those frozen strain assemblies.

The exact outside control behaves as expected: its target is the unique best
assembly with a 0.7342 margin and complete bin breadth. It also calibrates the
fact that target containment need not equal one for empirical reads, because
sequencing errors and assembly/read differences remove exact 21-mers.

## Provenance boundary

Sequence compatibility does not merge BioSample records. The Y7FG run uses
`SAMN12328921`, while the assembly uses `SAMN12329126`; Y7XP uses
`SAMN12328920` versus assembly `SAMN12329125`. Their collection dates and
BioProjects also differ. V12b must retain these discrepancies as metadata and
report the units as `strain_alias`, not `exact_biosample`.

This result is an identity and breadth audit, not a test of the neighborhood
caller. No HDE04/HDE06 call, sensitivity, specificity or abundance conclusion
is made here. The original exact-BioSample V12a2 gate remains correctly
recorded as failed even though the separately preregistered alias route passed.

## Next authorized experiment

Freeze one consolidated V12b manifest containing:

- the preregistered exact-BioSample HDE04 and DSM/background units from V12a;
- Y7FG and Y7XP as the two `strain_alias` HDE06 units from V12a3; and
- `SRR22121293` as the exact-BioSample outside-both control.

Then run the already frozen neighborhood caller without retraining at the
preregistered depth series. Primary caller gates remain those defined in the
V12a design; alias provenance should be a stratification variable, not a
threshold-selection input.

## Reproduction

```bash
uv run python kmer_sphere_v12a3_identity_audit.py --freeze-panel
scripts/download_v12a3_identity_panel.sh
uv run python kmer_sphere_v12a3_identity_audit.py
```

Artifacts:

- preregistration: `docs/kmer-sphere-v12a3-preregistration.md`;
- frozen panel: `results/kmer_sphere_v12a3_panel.json`;
- complete identity audit: `results/kmer_sphere_v12a3_identity.json`;
- implementation: `kmer_sphere_v12a3_identity_audit.py`;
- downloader: `scripts/download_v12a3_identity_panel.sh`; and
- tests: `test_kmer_sphere_v12a3_identity_audit.py`.

Downloaded FASTQ files remain ignored under `data/v12a3/`; their exact sizes,
MD5 values and pair counts are retained in the result artifact.
