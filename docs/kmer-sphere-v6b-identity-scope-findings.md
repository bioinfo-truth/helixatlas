# K-mer sphere v6b nearest-neighbor identity-scope findings

## Executive conclusion

Neither frozen nearest pair passed at terminal or pair-clade scope. The formal
v6b decisions are therefore:

| Frozen pair | Selected scope | Advance to read validation |
|---|---|---|
| HDE06--1A8_2 | `unresolved` | no |
| HDE04--Ncuspy 516 | `unresolved` | no |

This failure is not an absence of local strain information. In the expanded
291-assembly universe, the four
terminal genomes still retained 48--95 independently spaced, two-island
150 bp anchors, well above the frozen minimum of 12. They failed because only
28.4--43.5% of the reference-selected terminal anchors survived, below the
frozen 80% stability gate.

The decisive finding is panel truncation. V6 defined nearest neighbors only
among assemblies with at most 100 contigs. Once fragmented assemblies were
allowed to invalidate marker uniqueness, each focal pair acquired closer
competitors. Consequently, neither the original terminal edges nor the
two-member pair-clades are stable catalog-level identity units.

## Frozen design and catalog delta

The [preregistration](kmer-sphere-v6b-identity-scope-preregistration.md) was
frozen after metadata inspection and before any catalog-delta FASTA was
downloaded. Metadata came from the official
[NCBI Datasets genome report API](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/api/)
for [*Segatella copri*, taxid 165179](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=165179&mode=Info).

The API returned 1,156 reports. After collapsing to current 3--5 Mb RefSeq GCF
assemblies, 292 remained. The already inspected v6 reference panel contained
129. Of the catalog delta, five assemblies met the original at-most-100-contig
rule and formed a prospectively unopened challenge; 157 assemblies with
101--500 contigs formed a presence-only adversarial panel. One assembly with
more than 500 contigs was excluded.

The five higher-quality challenge genomes came from two submitter cohorts not
represented in v6. Their release dates predate v6, so they are a catalog delta,
not a temporal confirmation set. Incomplete assemblies were used only in the
valid direction: observing a marker invalidated uniqueness, while failure to
observe it supplied no confirming evidence.

## Edge and anchor definitions

A terminal marker was a canonical 31-mer present exactly once in one focal
assembly and absent from all other 128 v6 assemblies, including the paired
neighbor. A pair-clade marker occurred exactly once in both frozen pair
members and was absent from the other 127 reference genomes.

Overlapping markers were merged into event islands. A usable island required
at least three exact marker 31-mers. Each 150 bp anchor required two separated
usable islands, at least 60 bp total marker span, and at least 10 kb separation
from the next selected anchor. Prior v1--v5 HDE04/HDE06 truth coordinates were
masked. This retained the two-event phase mechanism supported in v5 without
reusing v6's failed three-island requirement.

## Terminal-edge results

| Terminal | Reference markers | Catalog-delta markers | Expanded markers | Reference anchors | Catalog-delta anchors | Expanded anchors | Expanded survival |
|---|---:|---:|---:|---:|---:|---:|---:|
| HDE06 | 1,514,646 | 1,499,034 | 938,767 | 131 | 128 | 57 | 43.5% |
| 1A8_2 | 1,463,595 | 1,442,432 | 649,442 | 271 | 262 | 95 | 35.1% |
| HDE04 | 900,777 | 782,669 | 479,749 | 141 | 110 | 48 | 34.0% |
| Ncuspy 516 | 642,855 | 564,673 | 275,263 | 275 | 224 | 78 | 28.4% |

The five higher-quality catalog-delta genomes did not destabilize the
HDE06--1A8_2 terminal distinction: anchor survival was 97.7% for HDE06 and
96.7% for 1A8_2. HDE04 and Ncuspy 516 survived at 78.0% and 81.5%, so the pair
already failed the symmetric 80% terminal gate before the fragmented screen.

All four terminal members retained more than 12 expanded anchors, and every
surviving anchor satisfied the two-island, three-markers-per-island, spacing,
copy, and prior-coordinate rules. The formal failure was stability rather than
absolute anchor count.

## Pair-clade results

| Pair-clade member | Reference markers | Catalog-delta markers | Expanded markers | Reference anchors | Catalog-delta anchors | Expanded anchors | Expanded survival |
|---|---:|---:|---:|---:|---:|---:|---:|
| HDE06 | 922,950 | 915,197 | 66,384 | 150 | 147 | 8 | 5.3% |
| 1A8_2 | 922,950 | 915,197 | 66,384 | 286 | 276 | 10 | 3.5% |
| HDE04 | 169,962 | 109,610 | 22,192 | 80 | 39 | 8 | 10.0% |
| Ncuspy 516 | 169,962 | 109,610 | 22,192 | 180 | 95 | 16 | 8.9% |

The coarser two-member clades did not rescue identity. HDE06--1A8_2 shared
markers were largely present in Y7XP, Y7FG, and MSK.21.44; only 8 and 10
expanded anchors survived on the two focal assemblies. HDE04--Ncuspy shared
markers were similarly carried by MGYG-HGUT-03697, AF98-27, and other catalog
assemblies. Calling either frozen pair a clade would therefore be too narrow.

## Expanded-neighbor diagnostic

The 4,096-element canonical 21-mer sketch used in v6 was applied
descriptively to the unopened catalog delta. These distances are operational
genomic distances, not ANI estimates or a recombination-aware phylogeny.

| Focal genome | V6 frozen neighbor (distance) | Closest catalog-delta genome (distance) | Catalog-delta contigs |
|---|---|---|---:|
| HDE06 | 1A8_2 (0.566) | Y7XP, `GCF_016803255.1` (0.512) | 185 |
| 1A8_2 | HDE06 among focal comparison | Y7XP, `GCF_016803255.1` (0.483) | 185 |
| HDE04 | Ncuspy 516 (0.480) | MGYG-HGUT-03697, `GCF_902399905.1` (0.436) | 192 |
| Ncuspy 516 | HDE04 among focal comparison | MGYG-HGUT-03697, `GCF_902399905.1` (0.367) | 192 |

The closest new entries sit just beyond the old 100-contig cutoff. They also
produce the largest exact marker overlaps. For example, Y7XP contained
685,276 of the HDE06--1A8_2 reference pair-clade markers, while
MGYG-HGUT-03697 contained 106,210 of the HDE04--Ncuspy pair-clade markers.
This concordance supports the panel-truncation interpretation.

## Interpretation and next decision

V6b rejects the idea that the two originally frozen pairs are sufficient
identity units. It does not reject local-path detection. The surviving
terminal anchors show that many reads could still provide focal-strain
evidence, but the fraction that remains unique changes too much when nearby
catalog genomes are admitted. A caller trained now would attach an unstable
strain name to evidence that more safely belongs to a larger neighborhood.

The next audit should therefore precede any read simulation:

1. build an assembly-quality-aware neighborhood graph over all 292 current
   3--5 Mb RefSeq genomes, using fragmented genomes as positive containment
   evidence rather than excluding them from neighbor discovery;
2. expand the HDE06 neighborhood to include at least Y7XP, Y7FG, MSK.21.44,
   and 1A8_2, and the HDE04 neighborhood to include at least Ncuspy 516,
   MGYG-HGUT-03697, AF98-27, and the closest gSpreadC genomes;
3. obtain improved assemblies or raw-read support for the closest fragmented
   competitors, because incomplete assemblies cannot confirm marker absence;
4. freeze a larger operational neighborhood edge and repeat the exact
   presence-only audit; and
5. proceed to read-level validation only after that larger edge is stable.

This follows the biological principle motivating the project: only local
branch sequence can prove a strain or neighborhood, and evidence shared before
or after that branch should remain deliberately unassigned.

## Reproducible artifacts

- Frozen design: `docs/kmer-sphere-v6b-identity-scope-preregistration.md`
- Frozen metadata panel: `results/kmer_sphere_v6b_identity_scope_panel.json`
- Sequence/checksum manifest:
  `results/kmer_sphere_v6b_identity_scope_sequence_manifest.json`
- Audit and decisions: `results/kmer_sphere_v6b_identity_scope_audit.json`
- Complete island/anchor tables:
  `results/kmer_sphere_v6b_identity_scope_tables.json.gz`
- Figure: `results/kmer_sphere_v6b_identity_scope_summary.png`
- Code: `kmer_sphere_v6b_identity_scope.py`
- Tests: `test_kmer_sphere_v6b_identity_scope.py`

The formal run processed 129 reference assemblies and 162 catalog-delta
assemblies in 414.3 seconds with 1.92 GB peak RSS. All 162 newly downloaded
FASTA files passed gzip integrity checks and are locked by SHA256 in the
sequence manifest.
