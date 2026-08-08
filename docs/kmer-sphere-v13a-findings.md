# K-mer sphere V13a external empirical panel audit

## Decision

V13a is complete as a metadata-only availability audit. V13b is **not
authorized**. The frozen public-data query supplies a strong HDE04 stratum and
enough near-boundary isolates, but it supplies no new HDE06 biological unit and
the distance-spanning backgrounds come from only one study. No new FASTQ was
downloaded, no sequence was inspected, and neither signatures nor caller
thresholds were changed.

This is a panel-availability stop, not evidence that the locked caller failed.

## Frozen design and reconciliation

The candidate universe was frozen before the ENA query from the intersection
of the V7 classified catalog and the current V10 snapshot:

| Candidate stratum | Frozen assemblies |
|---|---:|
| HDE04 neighborhood | 42 |
| HDE06 neighborhood | 5 |
| nearest outside-both | 40 |
| distance-spanning outside-both | 40 |
| total | 127 |

The ENA query requested all paired Illumina genomic WGS runs at taxon 165179.
The count endpoint returned 159 and the result endpoint returned exactly 159
rows. Of these, 39 candidate units linked uniquely and 120 did not link to the
frozen candidate universe; no row was ambiguously linked. All 39 linked runs
passed the local count, mean-read-length, coverage and two-file URL/byte/MD5
checks. V12b run and BioSample identifiers remained explicit exclusions.

## Available new biological units

| Role | Provenance | New eligible units | Study structure |
|---|---|---:|---|
| HDE04 | exact BioSample | 20 | 3 studies |
| HDE06 | exact BioSample | 0 | 0 studies |
| HDE04 | provisional strain alias | 1 | 1 study; not needed for the gate |
| HDE06 | provisional strain alias | 0 | 0 studies |
| near-boundary outside-both | exact BioSample | 10 | 1 study |
| distance-spanning background | exact BioSample | 3 | 1 study |

The HDE04 exact units comprise two MiSeq isolates from PRJNA895213, one HiSeq
2500 isolate from PRJNA1187550 and 17 NextSeq isolates from PRJNA1273087. Thus
the biological-unit count is large, but 17/20 units are study-clustered and a
future analysis must retain study and instrument blocking.

All 13 new exact negative units come from PRJNA895213 on MiSeq: ten are in the
nearest-outside stratum and three are distance-spanning backgrounds. They are
distinct BioSamples and useful biological challenges, but they do not provide
the preregistered cross-study background replication.

The only linked HDE06 data were the Y7FG and Y7XP provisional aliases already
used in V12b. Both were correctly excluded as old units. No new HDE06 alias was
available for a sequence-identity recovery audit. The one new provisional
alias was HDE04 SG-1727; because HDE04 already exceeds its exact-provenance
gate, inspecting that alias would not resolve either failed V13b gate and was
not authorized.

## Gate audit

| Preregistered gate | Result | Pass |
|---|---:|:---:|
| ENA count equals retrieved rows | 159 = 159 | yes |
| new exact HDE04 units | 20 / 3 required | yes |
| HDE04 studies | 3 / 2 required | yes |
| new exact HDE06 units | 0 / 3 required | **no** |
| HDE06 studies | 0 / 2 required | **no** |
| new exact near-boundary units | 10 / 4 required | yes |
| new exact background units | 3 / 3 required | yes |
| background studies | 1 / 2 required | **no** |
| new BioSamples distinct | 33 / 33 unique | yes |
| selected runs distinct | 33 / 33 unique | yes |
| selected FASTQ tuples reconcile | all selected tuples valid | yes |

Eight gates pass and three fail. The conjunction therefore remains false.
Technical downsampling cannot repair either failure because it does not create
new biological units or new study provenance.

## Interpretation for the branch-band hypothesis

The result supports the experimental logic, but it does not yet test the
branch-band geometry. V13a deliberately did not scan reads. It froze
marker-coordinate coverage, island coverage, normalized longest internal gap,
entrance/core/exit density and entrance-to-exit balance as secondary,
non-tuning diagnostics for V13b.

Those quantities address the earlier concern about sparse read points more
directly than a global embedding: reads are projected onto predefined local
branch coordinates, and support is assessed as continuity and density along
that branch. They cannot establish HDE06 presence without independent HDE06
biological material. A visually dense band reconstructed from the two reused
V12b aliases would only repeat existing evidence.

## What is established

- The latest frozen public metadata contain ample new HDE04 isolate reads and
  ten new exact near-boundary negative isolates.
- Candidate, metadata, unit and file-tuple accounting are internally
  reconciled.
- The locked V8b caller, V7/V8 signatures and V11 independent oracle remain
  untouched and available for a future confirmatory experiment.
- The proposed branch-band metrics now have coordinate-level definitions and
  cannot be used to tune calls retrospectively.

## What is not established

- No new HDE06 biological replication was found.
- Background specificity is not replicated across studies.
- No detection limit, empirical specificity or branch-band separation was
  measured in V13a.
- HDE04/HDE06 remain frozen neighborhood labels, not terminal-strain labels.
- No terminal-strain or open-world claim is authorized.

## Recommended next action

Do not run the full V13b factorial yet. First satisfy the two missing data
strata under a separately frozen acquisition/recovery contract:

1. obtain at least three new HDE06 isolate BioSamples spanning at least two
   studies, preferably newly sequenced paired Illumina WGS if no public exact
   records exist;
2. add at least one eligible distance-spanning background BioSample from a
   study independent of PRJNA895213; and
3. repeat only the metadata/provenance gate. Once it passes, freeze the V13b
   sensitivity/specificity endpoints before any FASTQ download.

The future V13b panel can then use the available exact HDE04 units, three
distinct empirical backgrounds and depths 1.0x, 0.5x, 0.25x and 0.125x. Study,
instrument, target unit and background must remain blocked factors. Branch-band
diagnostics should be reported alongside, never substituted for, the frozen
caller decision.

## Reproducible artifacts

- Preregistration: `docs/kmer-sphere-v13a-preregistration.md`
- Frozen contract: `results/kmer_sphere_v13a_contract.json`
- Raw ENA snapshot: `results/kmer_sphere_v13a_ena_raw.json.gz`
- Machine-readable decision: `results/kmer_sphere_v13a_panel_audit.json`
- Implementation: `kmer_sphere_v13a_panel_audit.py`
- Tests: `test_kmer_sphere_v13a_panel_audit.py`
