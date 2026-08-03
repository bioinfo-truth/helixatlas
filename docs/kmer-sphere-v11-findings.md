# K-mer sphere v11 independent-oracle and full-depth breadth findings

## Executive conclusion

V11 passed both frozen validation arms:

1. an independent DNA-string oracle reproduced every frozen V9 FASTQ anchor
   count and every call without invoking the numeric `scan_pairs` path; and
2. the unchanged `sparse_o8_t8_c050` caller detected all 19 frozen
   neighborhood representatives at 0.5x abundance in approximately 10x
   full-depth libraries, while returning the exact truth for four
   nearest-outside boundary controls.

The result closes two concrete risks: shared numeric-scanner bias and narrow
full-depth sentinel coverage. It authorizes empirical-FASTQ or future
non-empty catalog validation. It does **not** authorize an open-world or
terminal-strain claim, because these representatives helped define the
neighborhoods and the independent oracle begins from the same materialized
read strings rather than independently reconstructing fragments from genome
coordinates.

![V11 independent-oracle and breadth summary](../results/kmer_sphere_v11_summary.png)

## Frozen questions and design

No v7/v8 identity signatures or v8b decision thresholds were changed. The
caller still requires:

- at least 8 occupied identity anchors;
- at least 8 total phased fragments; and
- no more than 50% of phased mass at one anchor.

The two arms tested different failure modes.

| Arm | Independent unit | Frozen material | Primary risk tested |
|---|---:|---|---|
| String oracle | 19 V9 FASTQ libraries | 249 anchors; 19 × 249 comparisons | Accidental agreement caused by reusing the numeric scanner |
| Breadth | 19 representative + 4 boundary libraries | 0.5x target plus 9.5x DSM 18205 background | A full-depth result that works only for a small sentinel subset |

The oracle decoded canonical 31-mer integers to DNA strings, added reverse
complements, and constructed an independent Aho--Corasick matcher containing
21,106 patterns and 514,594 automaton states. It never called the production
numeric `scan_pairs` function.

The breadth panel included all 14 frozen HDE04 representatives and all 5
HDE06 members. It covered 13 HDE04 submitter cohorts and 4 HDE06 submitter
cohorts. Each representative was tested in its own seeded library at 0.5x
target coverage plus 9.5x background coverage with a 0.2% substitution rate.
Four first-two nearest-outside controls probed the frozen neighborhood
boundaries. FASTQ materialization, manifest truth, and scanning were all
required to agree exactly.

## Main results

| Endpoint | Result | Frozen gate |
|---|---:|---:|
| Oracle libraries completed | 19/19 | 19/19 |
| Oracle library-by-anchor counts exact | 4,731/4,731 | all exact |
| Oracle calls exact | 19/19 | all exact |
| Low-abundance representatives called | 19/19 | 19/19 |
| HDE04 representatives called | 14/14 | 14/14 |
| HDE06 representatives called | 5/5 | 5/5 |
| Submitter cohorts represented by successful calls | HDE04 13/13; HDE06 4/4 | all |
| Boundary controls with exact truth | 4/4 | 4/4 |
| Absent-label false calls | HDE04 0; HDE06 0 | zero |
| Materialized paired reads | 2,681,793 | complete |
| Manifest/FASTQ anchor counts and calls | all exact | all exact |
| Peak resident memory | 0.296 GB | <16 GB |
| Total elapsed time | 469.2 s | informational |

The oracle arm took 28.2 seconds. The full-depth breadth arm took 441.0
seconds. Both completed in one formal run and `all_pass=true`.

## Independent-oracle analysis

The numeric production scanner and the independent string matcher lay on a
perfect count diagonal. There were zero differing counts among 4,731
library-by-anchor cells, pair totals and gzip FASTQ checksums matched, and the
two paths emitted identical calls.

This is stronger than the earlier manifest-versus-FASTQ comparison in one
important respect: the matching algorithm itself is now independent. Integer
rolling/canonicalization errors, reverse-complement handling mistakes, or an
off-by-one defect in the production scanner would not automatically be
copied into the Aho--Corasick string matcher.

The independence boundary is nevertheless precise. The oracle reads the same
materialized FASTQ sequences and uses the same frozen anchor definitions. It
does not independently derive read coordinates, insert geometry, or
substitution events from the source genomes. V11 therefore validates exact
sequence matching, not the entire simulator at coordinate level.

## Full-depth breadth and band geometry

![V11 per-representative evidence breadth](../results/kmer_sphere_v11_breadth.png)

Every representative produced a distributed sparse band rather than a
single-locus pile-up. The evidence margins were:

| Label | n | Occupied anchors, min / median / max | Phased mass, min / median / max | Maximum single-anchor fraction, max | Effective anchors, min / median / max |
|---|---:|---:|---:|---:|---:|
| HDE04 | 14 | 13 / 19.5 / 25 | 14 / 23 / 28 | 0.143 | 12.25 / 17.94 / 23.52 |
| HDE06 | 5 | 25 / 30 / 40 | 26 / 33 / 48 | 0.097 | 22.35 / 27.92 / 36.00 |

The concentration cap was not close to binding: the largest observed
single-anchor fraction was 0.143 for HDE04 and 0.097 for HDE06, far below
0.50. Occupancy and total phased mass are therefore the active low-abundance
constraints in this panel.

The lowest-margin positive was HDE04 accession `GCF_026095215.1`, with 13
occupied anchors and 14 phased fragments. It passed the 8/8 thresholds, but
its margin is materially smaller than the weakest HDE06 result. HDE04 should
therefore be the first target for reduced-coverage, indel, quality-profile,
and coverage-bias stress tests.

Occupied-anchor bandwidth CV ranged from 0 to 0.429 for HDE04 and from 0.188
to 0.404 for HDE06. This supports the intended qualitative picture: presence
is carried by breadth across local branch anchors, while uneven support is
allowed. V11 does not freeze bandwidth CV as a new decision feature; it
remains a diagnostic until tested prospectively.

One frozen HDE04 representative, `GCF_052350985.1`, is absent from the V10
current-RefSeq snapshot but was retained to preserve the preregistered panel.
Its successful call is a frozen-panel result, not evidence about the present
catalog.

## Boundary controls

The four nearest-outside controls returned the exact expected labels:

| Accession | Expected | Observed |
|---|---|---|
| `GCF_009494395.1` | none | none |
| `GCF_019249655.2` | HDE06 | HDE06 |
| `GCF_019249805.2` | HDE04 | HDE04 |
| `GCF_009494655.1` | HDE04 | HDE04 |

Three controls are outside one frozen neighborhood while belonging to the
other; one is outside both. This is a useful cross-neighborhood specificity
check, but it is a small boundary set and should not be interpreted as broad
open-world specificity.

## What the result establishes

- The frozen numeric anchor scan is exactly reproducible by an independently
  implemented DNA-string matcher on existing materialized FASTQ.
- The sparse-band rule is not dependent on only the V10 sentinel genomes: all
  19 frozen representatives pass at low abundance and full library depth.
- Successful evidence is broad and low-concentration, consistent with the
  hypothesis that local branch breadth, rather than isolated read proximity,
  supports neighborhood presence.
- The full V11 workload is practical on a laptop-class memory budget.

## What the result does not establish

- The representatives are not external test genomes: they were used to
  define the frozen neighborhoods.
- The deterministic panel is a census of frozen representatives, not a random
  sample supporting a population confidence interval.
- Simulated libraries contain substitutions and fixed inserts, but not
  empirical quality distributions, indels, extraction bias, GC-dependent
  coverage, contamination, or platform artifacts.
- The coordinate/materialization layer lacks a separately implemented
  genome-to-read oracle.
- Four boundary controls cannot estimate open-world false-positive rates.
- The V10 temporal catalog delta was empty, so V11 still cannot make a
  prospective catalog-generalization claim.
- Calls remain neighborhood labels. They do not prove a unique terminal
  strain when nearby strains share the same local branches.

Accordingly, the formal decisions are
`advance_to_empirical_or_future_catalog_validation=true` and
`advance_to_open_world_claim=false`.

## Prioritized improvement directions

1. **Empirical FASTQ validation.** Use isolate reads or controlled mock
   communities with real quality scores, indels, coverage bias, and laboratory
   artifacts. Preserve the frozen signatures and caller for the first audit.
2. **Coordinate-level independent oracle.** Independently reconstruct a small
   set of seeded fragments from genome coordinates and CIGAR-like edit logs,
   then compare sequence, pair identity, and anchor truth before FASTQ scan.
3. **HDE04 margin stress.** Center a frozen coverage/error matrix on
   `GCF_026095215.1` and other low-margin HDE04 representatives. Estimate the
   failure surface below 0.5x and under indel/quality-dependent errors.
4. **Prospective non-empty catalog delta.** Repeat the metadata-first V10
   procedure only after new eligible RefSeq accessions appear. Freeze metadata
   before downloading sequences and keep the open-world endpoint untouched
   until then.
5. **Broader boundary challenges.** Add more outside-both genomes and close
   nonmembers selected without inspecting signature outcomes. Include mixtures
   containing multiple nearby nonmembers.
6. **Performance engineering after evidence expansion.** The current 0.296 GB
   peak is already safe; runtime can later be reduced with a serialized
   automaton, chunked parallel scans, or a compact index without changing the
   scientific rule.

## Reproducibility and artifacts

Run from the repository root:

```bash
uv run python kmer_sphere_v11_validation.py --prepare-panel
uv run python kmer_sphere_v11_validation.py
uv run python -m unittest
```

Committed artifacts:

- preregistration: `docs/kmer-sphere-v11-preregistration.md`;
- frozen library panel: `results/kmer_sphere_v11_panel.json`;
- complete validation record: `results/kmer_sphere_v11_validation.json`;
- summary figure: `results/kmer_sphere_v11_summary.png` and `.pdf`;
- per-representative breadth figure: `results/kmer_sphere_v11_breadth.png`
  and `.pdf`;
- implementation: `kmer_sphere_v11_validation.py`; and
- tests: `test_kmer_sphere_v11_validation.py`.

Generated FASTQ/manifests occupy approximately 530 MB under ignored
`data/v11/`. Their individual checksums and pair counts are retained in the
validation JSON.
