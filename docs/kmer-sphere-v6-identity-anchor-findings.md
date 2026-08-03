# K-mer sphere v6 identity-anchor feasibility findings

## Executive conclusion

The preregistered audit did **not** pass, so a read-level identity caller should
not yet be implemented under the frozen v6 definition. This is not because the
targets lack local identity information. Against 128 non-target RefSeq
assemblies, HDE04 retained 131 and HDE06 retained 51 independent, copy-aware,
two-island 150 bp anchors after external challenge. Both are far above the
frozen minimum of 12.

The formal failure has two causes. First, HDE06 discovery anchors generalized
poorly to a source-isolated challenge cohort: 51/73 survived (69.9%), below the
80% gate. One previously unseen close genome, 1A8_2, alone contained 935,620
of HDE06's 2,486,490 discovery-terminal 31-mers. Second, neither target met the
frozen requirement that 90% of surviving anchors contain at least three marker
islands. Every selected surviving anchor contained exactly two islands.

V6 therefore separates feasibility from confirmation:

1. the finite panel contains many local paths that can anchor HDE04/HDE06
   terminal-edge evidence;
2. discovery-only uniqueness is optimistic, especially for HDE06;
3. the current HDE04--HDE06 pair is not a nearest-neighbor strain test; and
4. the three-island requirement is stricter than the two-event phase mechanism
   established by v5, but it cannot be relaxed after inspection.

The correct next experiment is a new, separately frozen nearest-neighbor edge
audit, not immediate caller tuning.

## Frozen design

The [preregistration](kmer-sphere-v6-identity-anchor-preregistration.md) was
written after metadata inspection but before any v6 marker presence scan. The
source universe was the current NCBI RefSeq bacterial catalog for
[*Segatella copri*, taxid 165179](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=165179).
Eligibility required a live 3--5 Mb assembly with at most 100 contigs and a
RefSeq FASTA path.

The resulting panel contained 129 assemblies. Assembly submitter was the
blocking variable because the RefSeq annotation BioProject was shared by all
entries. Eleven submitter cohorts containing 112 genomes formed discovery;
six completely disjoint submitter cohorts containing 17 genomes formed the
external challenge. The HDE target submitter was forced into discovery so
HDE04/HDE06 competed with available same-source HDC/HDD genomes.

The assembly, not the k-mer or window, was the independent biological unit.
Exact accessions, versions, split assignments, observed sizes, FASTA SHA256
values, and sketch checksums are frozen in the panel artifact.

## Operational edge and anchor definition

A 4,096-element bottom sketch of canonical 21-mers supplied a deterministic
neighbor-joining guide tree. It is a genomic-distance guide tree, not a
recombination-aware species phylogeny; branch lengths should be interpreted
only within this audit.

For each target, a discovery terminal marker was a canonical 31-mer that was:

- present exactly once in the target complete assembly;
- absent from every other discovery assembly; and
- outside a 10 kb mask around every retained v1--v5 truth window.

Challenge genomes were then opened. A marker survived only if it was absent
from every challenge assembly as well. Overlapping marker k-mers were merged
into islands so one SNP did not become 31 pseudoreplicated events. A 150 bp
anchor required at least two separated islands and at least 60 bp marker span.
Selected anchors were at least 10 kb apart.

## Marker and anchor results

| Target | Single-copy target 31-mers | Discovery-terminal markers | Challenge-surviving markers | Marker survival | Discovery anchors | Surviving anchors | Anchor survival |
|---|---:|---:|---:|---:|---:|---:|---:|
| HDE04 | 4,024,168 | 933,512 | 900,777 | 96.5% | 138 | 131 | 94.9% |
| HDE06 | 3,953,192 | 2,486,490 | 1,514,646 | 60.9% | 73 | 51 | 69.9% |

All 182 challenge-surviving anchors were outside prior-study masks, at least
10 kb apart within each contig, and composed only of target-single-copy markers
absent from all 128 competitor assemblies. Coordinate feasibility is therefore
substantial even after the formal gate failure.

HDE04 generalized well: no individual challenge assembly contained more than
0.82% of its discovery-terminal markers. HDE06 behaved differently. The
challenge isolate 1A8_2 (`GCF_051861805.1`) contained 935,620 markers, or
37.6% of the discovery set. The next-highest HDE06 overlap was only 0.41%.
This single close competitor accounts for most of the HDE06 marker loss and
shows why a source-isolated challenge is necessary.

## Distance context

The guide tree also rejects an assumption implicit in earlier versions:
HDE04 and HDE06 are not each other's closest strains in this panel.

| Target | Nearest panel genome | Split | Sketch distance | HDE04--HDE06 distance |
|---|---|---|---:|---:|
| HDE04 | Ncuspy 516 (`GCF_054890165.1`) | discovery | 0.480 | 0.826 |
| HDE06 | 1A8_2 (`GCF_051861805.1`) | challenge | 0.566 | 0.826 |

These are sketch distances, not ANI estimates. Their relative ordering is the
important result: previous HDE04--HDE06 experiments tested two fairly separated
genomic backgrounds, not the hardest terminal-edge distinction available.

## Frozen gate decision

| Gate | HDE04 | HDE06 | Threshold |
|---|---:|---:|---:|
| Surviving independent anchors | 131, pass | 51, pass | at least 12 |
| Discovery-anchor survival | 94.9%, pass | 69.9%, fail | at least 80% |
| Surviving anchors with at least 3 islands | 0%, fail | 0%, fail | at least 90% |
| Prior-window overlaps | 0, pass | 0, pass | 0 |
| Copy/panel violations | 0, pass | 0, pass | 0 |

Consequently `all_pass=false` and `advance_to_caller=false`.

The three-island failure should be read precisely. It does not say that the
anchors contain only one edit: every retained anchor contains two separated
marker islands, the frozen minimum path definition. It says that a third
separated island within the same 150 bp read span is uncommon after overlapping
31-mers are correctly merged. Changing the 90% threshold now would invalidate
the preregistration, so any two-island design must be a new experiment.

## Decision and next experiment

Do not yet build the full abundance caller. First run an identity-scope audit
centered on the actual nearest edges:

1. HDE06 versus 1A8_2 and their nearest alternatives;
2. HDE04 versus Ncuspy 516 and their nearest alternatives;
3. terminal-strain identity versus a coarser identifiable clade for each pair;
4. two phase-separated islands as the mechanistic minimum, with redundancy
   measured by markers per island and independently spaced loci rather than a
   post hoc third-island requirement;
5. a new temporal or newly sourced genome cohort reserved for open-set
   confirmation.

If terminal anchors collapse for either nearest pair, the caller must report
the coarser edge. If they remain numerous and externally stable, the surviving
anchor sets can enter a read-level test with explicit repeat, paralog, error,
and unknown-strain nulls. Abundance estimation remains downstream of identity.

## Reproducible artifacts

- Frozen design: `docs/kmer-sphere-v6-identity-anchor-preregistration.md`
- Panel: `results/kmer_sphere_v6_identity_anchor_panel.json`
- Audit decision: `results/kmer_sphere_v6_identity_anchor_audit.json`
- Complete island/anchor tables:
  `results/kmer_sphere_v6_identity_anchor_tables.json.gz`
- Guide tree: `results/kmer_sphere_v6_identity_anchor_tree.nwk`
- Figure: `results/kmer_sphere_v6_identity_anchor_summary.png`
- Code: `kmer_sphere_v6_identity_audit.py`
- Tests: `test_kmer_sphere_v6_identity_audit.py`

The formal run processed 129 assemblies in 251.8 seconds with 1.48 GB peak RSS.
All FASTA files passed gzip integrity checks; files missed by
`ncbi-genome-download`'s legacy manifest path were downloaded from their frozen
RefSeq FTP directories and verified against NCBI checksums.
