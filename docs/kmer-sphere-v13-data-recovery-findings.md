# K-mer sphere V13 public-data recovery findings

Status: complete through V13a5 on 2026-08-04. Three new HDE06 biological
units and an independent-study strict outside-both background are now
available. V13b remains blocked only by the HDE06 two-study replication gate.

## Main result

The original V13a availability failure was narrowed substantially. Exhaustive
exact BioSample and normalized strain/isolate recovery did not find HDE06, but
an independently frozen whole-genome read screen identified twelve strongly
HDE06-directed runs in PRJNA217052. Complete reads for the top three were then
downloaded, integrity checked, assembled without a reference and classified
with the unchanged V7 21-mer sketch boundaries. All three passed every frozen
gate.

| Run | BioSample | Strain | Read pairs | Retained bp | Scaffolds | N50 | d(HDE04) | d(HDE06) | Class |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| SRR26987571 | SAMN38500408 | F2-A12 | 1,920,334 | 4,520,788 | 124 | 92,730 | 0.8647 | 0.4707 | HDE06 |
| SRR26987561 | SAMN38500417 | F2-B5 | 1,591,839 | 4,386,567 | 132 | 88,898 | 0.8621 | 0.4744 | HDE06 |
| SRR26987551 | SAMN38500426 | F2-H5 | 2,297,090 | 4,320,436 | 120 | 97,470 | 0.8650 | 0.4712 | HDE06 |

All six FASTQs matched ENA's exact byte sizes and MD5 values. Every mate pair
identifier was synchronized, and parsed pair counts exactly matched ENA. The
three filtered draft assemblies are stored under ignored local data paths;
their paths and SHA-256 hashes are recorded in
`results/kmer_sphere_v13a5_de_novo_recovery.json`.

## Recovery sequence

| Stage | Frozen question | Result | Consequence |
|---|---|---|---|
| V13a2 | Can exact public run/assembly links fill either missing stratum? | 0 HDE06; 4 eligible independent-study backgrounds | Background gap resolved; HDE06 still missing |
| V13a3 | Do exhaustive normalized strain/isolate aliases hide HDE06? | 3 aliases: 1 HDE04 and 2 outside-both; 0 HDE06 | No identity-audit route to HDE06 |
| V13a4 | Does reference-wide whole-genome evidence point to HDE06 without using the caller? | 103/103 screened; 0 above the preregistered 0.50 gate; 12 global-best HDE06, all PRJNA217052 | Authorized an explicitly adaptive de novo follow-up, not a formal positive call |
| V13a5 | Do the top three adaptive candidates form usable HDE06 genomes? | 3/3 pass integrity, assembly and frozen identity gates | HDE06 unit-count gate recovered; study-replication gate still fails |

The V13a4 screen threshold was intentionally not relaxed after seeing the
data. V13a5 is labelled adaptive because its samples were selected from those
subthreshold rankings. De novo assembly supplies strong identity evidence, but
the same-study selection means the three units do not constitute independent
study replication or caller validation.

## Current gate audit

| Gate | Current state |
|---|---|
| At least 3 new HDE06 biological units | Pass: 3 |
| Distinct HDE06 BioSamples | Pass: 3 distinct BioSamples |
| HDE06 represented in at least 2 studies | **Fail: PRJNA217052 only** |
| Independent-study strict outside-both background | Pass: SGI.164 / SRR31382154 / PRJNA1187550 |
| Downloaded FASTQ provenance and pair integrity | Pass |
| V13b authorized | **No** |

The independent background is SGI.164 (`GCF_050313675.1`, `SRR31382154`,
`SAMN44795610`) from PRJNA1187550. Its frozen distances are 0.9045 to HDE04
and 0.8970 to HDE06. Download is deferred until the complete V13b panel is
authorized, avoiding unnecessary bulk acquisition while preserving the exact
FASTQ tuple in the recovery result.

## Minimum remaining acquisition

Only one additional HDE06 biological unit is required, but it must come from a
study other than PRJNA217052. It must be paired Illumina genomic WGS with at
least 20x metadata-implied coverage, exact byte/MD5 FASTQ provenance, and an
identity decision frozen before any caller use. Another PRJNA217052 isolate
would increase sample count but would not close the remaining gate.

Once that unit exists, freeze the final V13b panel and sensitivity/specificity
decision rules before downloading the deferred background or running the
locked caller. These recovery data do not authorize a terminal-strain or
open-world claim.
