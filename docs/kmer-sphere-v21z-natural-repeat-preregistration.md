# V21z natural genomic repeat phase quotient preregistration

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/126>

## Question and inference boundary

Does the V21y placement-conditioned molecule-level disjunctive phase factor
remain exact and local when its repeat ambiguity comes from *natural* exact
repeats in complete bacterial genomes instead of seeded synthetic fixtures?

This is a genome-level **revealed-development observational/stress audit**, not
a heldout qualification and not a production-caller promotion. A pass supports
the quotient representation on natural repeat structure; it does not authorize
V22, replace V19, or establish general copy-number qualification.

## Independent unit, nesting, and blocking

The source genome is the independent experimental unit. Locus, arm, and
technical layout are nested repeated observations within a genome and are not
counted as independent biological replicates. Six complete RefSeq genomes are
each represented by one natural same-contig exact-repeat locus.

Matched randomization is used across paired and unlinked arms: the unlinked
arms reuse the exact read and quality multisets of the paired arms with
molecule pairing removed, exactly as V21y's `unlinked_intersection` control.

## Frozen panel-selection rule

Selection may use assembly metadata, sequence completeness, accession exposure,
whole-genome distance, and *sequence structure only*. No caller or read outcome
is available during selection.

- Pool: current RefSeq bacteria `assembly_summary.txt` snapshot (URL and SHA-256
  frozen), filtered to complete, latest, full-representation genomes in the
  reference or representative RefSeq category.
- History: every `GCF_` accession referenced by the repository artifacts at the
  freeze commit (the audit records the list and count).
- Exclusion: no exact accession overlap with history; no candidate-to-history
  FastANI hit at the 80% reporting floor (pyfastani 0.6.2); maximum non-self
  candidate-pair ANI below the 95% cluster threshold.
- Diversity: one candidate per genus (first token of the organism name) in the
  seeded order.
- Locus requirement: each accepted genome must contain at least one valid
  natural repeat locus (rule below); genomes without one are skipped in seeded
  order until six genomes are frozen.
- All accessions, FASTA hashes, locus coordinates, seeds, and gates are frozen
  before any read outcome is generated.

### Natural repeat locus rule (sequence structure only)

For the genome's contigs, in FASTA order:

- an exact repeat of 120-300 bp occurring exactly twice in the whole genome on
  the same contig (maximal exact match; no third copy genome-wide);
- the repeat's own k-mer walk at k=20 is aperiodic (no duplicated k-mer inside
  one copy);
- the two copies are separated by a spacer of 40-800 bp;
- a spacer 20-mer, the 20-mer immediately before copy 1 (entrance), and the
  20-mer immediately after copy 2 (exit) each occur exactly once genome-wide;
- the derived carrier layout fits inside the contig: copy 1 at relative
  coordinate 100, path interval starts at 100, a 100 bp downstream path margin
  after copy 2, a 60 bp context tail, and the whole context is ACGT-only;
- a natural unique replacement segment of exactly the repeat length
  (aperiodic, all k-mers unique genome-wide, outside the locus window) exists
  for the unique-coordinate control, chosen deterministically, so one repeat
  copy is replaced 1:1 by an independent natural sequence.

The frozen layout is recorded per locus (copy starts, repeat length, spacer
length, context/path coordinates, entrance/exit/spacer 20-mers, hashes).

## Frozen replay design

Reuse the V21t -> V21u -> V21y -> local Top-K pipeline that V21y validated:

- real paired short reads materialized from each natural locus carrier
  (read length 100, exact Q40);
- insert mean 210 bp with sd 10 bp (narrow); symmetric-geometry control uses a
  flat insert sd of 1e9;
- read-start jitter layouts 0 and 5 bp (nested technical layouts, not
  independent observations);
- late paired-link opinions, persistent fragment scaffolds, and the
  placement-conditioned disjunctive phase factor from V21y;
- local Top-K with `top_k = 16` and `phase_log_weight_per_molecule = 1.0`;
- no entropy-driven pruning, adaptive K, posterior cutoff, biological hard
  threshold, parameter search, reference candidates, or global hypothesis
  Cartesian product.

### Arms

| Arm | Design |
| --- | --- |
| `asymmetric_single` | one ambiguous molecule; supported-one-copy and both-copy may tie, but conjunction must not gain extra phase mass |
| `symmetric_single` | same molecule with flat insert geometry; copy-1, copy-2, and both-copy explanations must remain tied |
| `redundant_same_information` | two independent molecules with the same copy-1-favoring constraint; repetition may add evidence but must not falsely resolve the copy quotient |
| `informative_intersection` | two independent molecules with opposite-geometry unique mates; the both-copy explanation should become uniquely best |
| `unlinked_intersection` | identical oriented reads/qualities with pairing removed; must publish no phase factor |
| `unique_coordinate_phased` | second repeat copy replaced by the natural unique segment; phased-minus-unlinked truth margin gain must be exactly +1 |
| `unique_coordinate_unlinked` | identical reads without pairing for the unique-coordinate carrier |
| `matched_major_only` | all bases from the major context; no alternate event may appear |

Six genomes x eight arms give 48 arm rows. The equal-conflict source controls
from V21y are replayed unchanged.

## Frozen gates

- every requested repeat/unique event is observable in the materialized reads;
- `asymmetric_single` and `redundant_same_information` retain multiple best
  explanations (conjunction not favored);
- `symmetric_single` retains three best explanations;
- `informative_intersection` makes the both-copy truth uniquely rank 1 with the
  expected competitor margin;
- `unlinked_intersection` publishes zero phase factors and preserves the
  matched read/quality multisets;
- `unique_coordinate_phased` minus `unique_coordinate_unlinked` truth margin
  gain is exactly +1.0;
- `matched_major_only` produces zero alternate events;
- candidate carrier unchanged; one factor per informative molecule; per-molecule
  phase mass <= 1.0; every factor and relation evaluated exactly once;
- no global hypothesis or placement product materialized; no upstream read,
  quality, cover, or insert evidence rescored;
- resource gates: complete local hypothesis space <= 32, priority queue <= 64,
  placement-network assignments <= 4, per-arm runtime <= 0.5 s, peak RSS < 2 GiB;
- exact regression replays: V21w margin gains at +1/+4, V21x 72 rescued / 24
  deliberately unrescued, V21y all checks true.

Any double counting, false unique resolution, truth/no-target safety failure,
candidate mutation, global state product, or resource alarm stops the audit.

## Stopping rule

Freeze accessions, FASTA hashes, loci, seeds, layouts, and all gates before any
read outcome is generated. Run once and publish every failed gate without
changing the panel, pipeline, thresholds, seeds, or exclusions. Fixture or
audit defects may be fixed transparently with an amendment recorded before the
accepted replay. The machine-readable source contract and selection audit are
the frozen record; the outcome runner is a separate phase that consumes them.
