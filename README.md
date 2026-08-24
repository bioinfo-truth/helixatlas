# HelixAtlas

HelixAtlas is an experimental platform for fast, alignment-free discovery in
genomic read space. This initial pilot tests whether two near-isogenic
bacterial haplotypes form a branching read manifold without using a reference
during embedding.

The baseline direct read map is:

```text
read -> canonical 15-mers -> fixed 8192-dimensional CountSketch
     -> fixed random projection -> 2-D UMAP visualization
```

The current recommended lightweight representation allocates 80% of its
energy to canonical 15-mer features and 20% to ordered 15-mer pairs at a
lag of 16 bases.

Genome coordinates and strain labels are retained only for evaluation and
plot coloring. They are not inputs to the embedding.

## Project wiki

The [project wiki](docs/wiki/README.md) provides a document-driven working
synthesis of HelixAtlas concepts, terminology, evidence boundaries, version
history, and current claims. Its core k-mer sphere and minimum-hypothesis model
includes the project owner's conceptual calibration; frozen preregistrations
and findings remain the primary experimental record.

## Versioned strain caller

V19 packages the independently validated HDE04/HDE06 branch-evidence caller as
release `1.0.0`. Verify the frozen marker database, then call a supported PE150
sample with explicit operating metadata:

```bash
uv sync
uv run helixatlas-strain-caller validate-release
uv run helixatlas-strain-caller call \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --reporting-target-depth 0.5 \
  --estimated-substitution-error 0.002 \
  --estimated-insert-size 350 \
  --context outside_background \
  --output sample.calls.json
```

The reporting depth is the abundance floor being assayed, not a pre-call
estimate of the unknown strain abundance. Missing or unsupported metadata
returns `abstain_unsupported` and suppresses calls; it is never a negative.
Malformed or mismatched FASTQ fails without a scientific result. See the
[release specification](docs/kmer-sphere-v19-production-release-spec.md) and
[operator runbook](docs/operations/strain-caller-v1-runbook.md).

## Lossless sphere-flow research layer

V20R adds a separate, versioned observation layer in which every paired FASTQ
record is an exact oriented walk on an implicit k-mer graph. It preserves the
original sequence, qualities, order, duplicates, mate identity, ambiguity, and
declared pair constraints; sparse node/edge flow is a rebuildable derived index.
It does not change or replace the V19 production caller.

```bash
uv run python -m helixatlas_sphere.cli encode \
  --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
  --output sample.sphere-store --k 31
uv run python -m helixatlas_sphere.cli validate --store sample.sphere-store
uv run python -m helixatlas_sphere.cli build-flow \
  --store sample.sphere-store --output sample.sphere-flow
```

See the [representation/API guide](docs/kmer-sphere-v20r-sphere-flow.md) and
[V20R findings](docs/kmer-sphere-v20r-sphere-flow-findings.md). The validated
claim is lossless representation fidelity and bounded engineering cost, not
strain detection or assembly performance.

V21 subsequently tested local entrance-to-exit reconstruction at 0.1–1x and
failed its heldout promotion gate. The negative result separates missing-edge
sampling limits from solver/ranking failures and pauses multi-strain
quantification work pending a new V21b design. See the
[V21 findings](docs/kmer-sphere-v21-path-reconstruction-findings.md).

V21b now freezes that remediation boundary: a V21-disjoint 6-genome
development panel and sealed 6-genome heldout panel, faithful overlapping and
gapped PE simulation, and evaluation-only truth-edge observability. It creates
no caller outcome and authorizes subsequent solver work on development genomes
only. See the [V21b preregistration](docs/kmer-sphere-v21b-observable-benchmark-preregistration.md).

V21c replaces the global no-revisit rule with a bounded repeat-aware state. On
the development-only, fully observable repeat slice it improved exact recovery
from 0/18 to 2/18 without changing non-repeat recovery or no-target reporting.
This establishes a real but insufficient expressivity gain; quality/error
modeling remains next. See the [V21c findings](docs/kmer-sphere-v21c-repeat-remediation-findings.md).

V21d consumes V20R Phred values and aggregates candidate evidence by independent
fragment. On the same development-only observable slice, exact recovery improved
from 24/54 to 39/54 while no-target alternate reports fell from 36/54 to 0/54.
Repeat recovery remains weak, and empirical quality shifts are not yet tested. See
the [V21d findings](docs/kmer-sphere-v21d-quality-likelihood-findings.md).

V21e models FR orientation and insert compatibility on candidate paths. Correct
mate association recovered 40/54 observable positives versus 31/54 with the same
R1/R2 multisets deliberately relinked. A softer non-veto form reached 42/54 with
no non-repeat regression, motivating joint rather than standalone pair scoring.
See the [V21e findings](docs/kmer-sphere-v21e-pair-geometry-findings.md).

V21f separates candidate generation from joint hypothesis scoring. It preserved
perfect non-repeat specificity/recovery and a positive pairing gain, but reached
42/54 (77.8%) observable exact recovery, below the frozen 80% gate. The exact
repeat truth was generated in all 18/18 cells, localizing the remaining failure to
copy-number ranking. V21g remains blocked. See the
[V21f findings](docs/kmer-sphere-v21f-joint-likelihood-findings.md).

V21f2 adds complete ordered traversal support within one observed mate. It crosses
the accuracy target at 45/54 (83.3%) with 0/54 no-target reports, but correct and
broken mate associations tie because the tested 100 bp path fits inside a PE150
mate. The frozen global pairing-gain gate therefore fails and heldout remains
sealed. See the [V21f2 findings](docs/kmer-sphere-v21f2-ordered-traversal-findings.md).

V21f3 separates those short paths from 360 bp pair-informative paths and sums a
continuous insert-length likelihood across unique fragments. The short result stays
at 83.3%, and correct links improve truth-top rank over broken links by 6.2 points,
but long exact recovery is only 9.7%, correct links trail broken links by 1.3 points,
and long no-target false alternates reach 70.4%. Candidate entropy falls only 2.2%.
The frozen contract therefore fails: long-path null calibration and
truth-preserving fragment likelihood must be remediated before heldout. See the
[V21f3 findings](docs/kmer-sphere-v21f3-pair-constraint-findings.md).

V21f4a tests a decodable fragment-by-pathlet embedding on the development-only
long-path panel. Correct pairing improves unsupervised source separation by 6.4
points, but global NMF reaches only 65.2% balanced accuracy and fails the frozen
factor-decoding gate. In contrast, direct candidate-to-fragment pathlet matching
reaches 98.2% versus 74.5% after mate links are broken. The representation is
therefore retained, while factor count is rejected as strain evidence; the next
step is a candidate-fair fragment/background likelihood. See the
[V21f4a findings](docs/kmer-sphere-v21f4a-pathlet-embedding-findings.md).

V21f4a2 replaces global factorization with a candidate-free sphere-branch
projection followed by graph-constrained path factors. It passes all frozen
development gates: 84.3% correct-link source accuracy versus 69.5% with broken
links, 84.0% distinct-path decoding, and a 19.1-point gain over global NMF. The
gain comes primarily from focusing on local bifurcation neighborhoods; graph
smoothing alone is insufficient. Gapped paths and 2/54 no-target branch cases
still require explicit fragment/background likelihood calibration. See the
[V21f4a2 findings](docs/kmer-sphere-v21f4a2-sphere-path-decomposition-findings.md).

V21f4b gives every candidate the same sphere-projected fragments and compares a
major-path basin plus background against major plus alternate plus background.
It eliminates the V21f3 long no-target failure (70.4% to 0%) and enforces complete
candidate-fragment accounting, but exact recovery remains 9.4%, pairing gain is
only 1.9 points, and gapped exact recovery is zero. Post-hoc attribution shows
that hard major/minor factor assignment excludes 10/42 truths and the retained
fragment cosine ranks only 6/28 remaining truths first. The next version must use
soft factor priors and ordered specific-edge/multi-pair voting. See the
[V21f4b findings](docs/kmer-sphere-v21f4b-fragment-background-likelihood-findings.md).

V21f4c replaces the hard factor filter with a soft prior and adds ordered
candidate-specific pathlet runs plus repeated-fragment voting. It preserves
candidate fairness and 0/54 no-target calls, but exact recovery remains 9.4% and
correct-minus-broken pairing gain falls to zero. Soft admission expands the
scored truth set from 28 to 35, yet only 4/35 rank first. Replicated runs occur in
28/35 truths and 30/35 winning candidates, showing that local path coherence is
not sufficient for strain-level phase. The next experiment must score joint mate
placements and the directed sphere interval between them. See the
[V21f4c findings](docs/kmer-sphere-v21f4c-soft-pathlet-voting-findings.md).

V21f4d explicitly enumerates paired placements with quality-aware sequence and
fragment-length likelihood. Exact recovery more than doubles from 9.4% to 21.3%
while retaining 0/54 no-target calls, but broken links reach 23.7%. The gain is
therefore marginal read-to-candidate alignment rather than linkage. The frozen
interval vote is rejected, and 360 bp candidates cannot physically represent the
420+/-15 bp narrow-gap fragments. The next version must extend every candidate
with common observed sphere flanks and score a conditional joint-versus-independent
mate likelihood ratio. See the
[V21f4d findings](docs/kmer-sphere-v21f4d-joint-mate-interval-findings.md).

V21f4e separates marginal mate alignment from conditional linkage and can append
the same observed sphere flanks to every candidate and arm. Correct exact rises to
36.6%, gapped exact to 12.5%, and no-target remains 0/54. Conditional LLR shows a
real +0.168 correct-minus-broken mechanism difference, but total exact pairing
gain is only +2.4 points; the strict 120-base flank arm reaches +4.76 points and
16.7% gapped exact. Raw LLR addition is rejected in favor of a future
candidate-relative linkage contrast. See the
[V21f4e findings](docs/kmer-sphere-v21f4e-flank-conditional-linkage-findings.md).

V21f4f subtracts the strongest leave-one-out major-basin linkage from each
candidate/fragment score and requires replicated positive fragments. The
replicated-support rate separates correct from broken pair association (63.4%
versus 44.5%), but it does not identify the sequence: exact recovery remains
35.6%, pairing gain remains +4.76 points, and the frozen linkage-separation gate
fails at +0.0021. Candidate-relative addition is rejected; the next experiment
must infer one connected alternate sphere path jointly across multiple paired
fragments. See the
[V21f4f findings](docs/kmer-sphere-v21f4f-relative-linkage-findings.md).

V21f4g stops at a preregistered three-case shared-path pilot. Connected
multi-fragment truth support appears in 2/3 cases and all three truth scores exceed
matched no-target controls, but the correct association improves candidate rank
in 0/3 and truth is top-three in only 1/3. The signal therefore proves alternate
block existence, not the exact sphere walk within that block. No broader panel was
opened; the next step is a same-case observed-edge equivalence audit. See the
[V21f4g findings](docs/kmer-sphere-v21f4g-shared-path-pilot-findings.md).

V21f4h resolves that pilot at directed-edge level. Truth beats the fixed wrong
competitor in all 3/3 cases with replicated truth-exclusive edges in all 3/3;
positive relative margins are +18.84 to +61.43. Absolute replicated edges also
occur in the evaluable no-target control, whose top-runner margin is only +0.27,
so the frozen null-safety gate fails. The identity signal is retained, but ranker
implementation waits for a small matched-null relative-margin audit. See the
[V21f4h findings](docs/kmer-sphere-v21f4h-edge-equivalence-audit-findings.md).

V21f4i projects those same fixed truth/competitor pairs onto three matched
no-target controls. All positive margins remain positive, but 0/3 exceed their
matched null envelope; the maximum absolute null margin is 1.00. Pairwise-exclusive
edges frequently belong to the major background, so candidate identity and strain
presence must be separate gates. The next design must condition edge evidence on a
major basin plus empirical null before using the V21f4h identity margin. See the
[V21f4i findings](docs/kmer-sphere-v21f4i-matched-null-margin-findings.md).

## Run

```bash
uv sync
uv run python -m unittest
uv run python -m unittest discover -s tests -v
uv run helixatlas-strain-caller validate-release
uv run python scripts/check_wiki.py
uv run python pilot.py
uv run python sensitivity.py
uv run python compare_vectorizers.py
scripts/download_whole_genome_panel.sh
uv run python whole_genome_benchmark.py
uv run python flow_band_validation.py
uv run python summarize_flow_band.py
uv run python linkage_diffusion_validation.py --outdir results
uv run python unitig_bubble_validation.py
uv run python summarize_unitig_bubble.py
uv run python kmer_sphere_test.py
uv run python kmer_sphere_v3_validation.py
uv run python summarize_kmer_sphere_v3.py
uv run python kmer_sphere_v4_validation.py --panel-only
uv run python kmer_sphere_v4_validation.py --development-only
uv run python kmer_sphere_v4_validation.py
uv run python kmer_sphere_v4_paralog_diagnostic.py
uv run python summarize_kmer_sphere_v4.py
uv run python kmer_sphere_v5_validation.py --panel-only
uv run python kmer_sphere_v5_validation.py --development-only
uv run python kmer_sphere_v5_validation.py
uv run python summarize_kmer_sphere_v5.py
scripts/download_v6_identity_panel.sh
uv run python kmer_sphere_v6_identity_audit.py
uv run python kmer_sphere_v6b_identity_scope.py --prepare-panel
scripts/download_v6b_identity_panel.sh
uv run python kmer_sphere_v6b_identity_scope.py
scripts/download_v7_neighborhood_panel.sh
uv run python kmer_sphere_v7_neighborhood_audit.py
uv run python kmer_sphere_v8_read_validation.py --prepare-panel
uv run python kmer_sphere_v8_read_validation.py
uv run python kmer_sphere_v8b_aggregation.py --prepare-panel
uv run python kmer_sphere_v8b_aggregation.py --development-only
uv run python kmer_sphere_v8b_aggregation.py
uv run python kmer_sphere_v9_fastq_audit.py --prepare-panel
uv run python kmer_sphere_v9_fastq_audit.py
uv run python kmer_sphere_v10_validation.py --freeze-catalog
uv run python kmer_sphere_v10_validation.py --prepare-panel
uv run python kmer_sphere_v10_validation.py
uv run python kmer_sphere_v11_validation.py --prepare-panel
uv run python kmer_sphere_v11_validation.py
uv run python kmer_sphere_v12a_metadata_audit.py --freeze-contract
uv run python kmer_sphere_v12a_metadata_audit.py
uv run python kmer_sphere_v12a2_data_recovery.py --freeze-contract
uv run python kmer_sphere_v12a2_data_recovery.py
uv run python kmer_sphere_v12a3_identity_audit.py --freeze-panel
scripts/download_v12a3_identity_panel.sh
uv run python kmer_sphere_v12a3_identity_audit.py
uv run python kmer_sphere_v15b_flank_continuity.py --prepare-contract
uv run python kmer_sphere_v15b_flank_continuity.py --build-markers
uv run python kmer_sphere_v15b_flank_continuity.py --development-only
uv run python kmer_sphere_v15b_flank_continuity.py
uv run python kmer_sphere_v15c_continuity_decoy.py --prepare-contract
uv run python kmer_sphere_v15c_continuity_decoy.py
uv run python kmer_sphere_v15d_materialized_pair_challenge.py --prepare-panel
uv run python kmer_sphere_v15d_materialized_pair_challenge.py --extract-candidates
uv run python kmer_sphere_v15d_materialized_pair_challenge.py --prepare-contract
uv run python kmer_sphere_v15e_scanner_matched_pair.py --prepare-panel
uv run python kmer_sphere_v15e_scanner_matched_pair.py --extract-candidates
uv run python kmer_sphere_v15e_scanner_matched_pair.py --prepare-contract
uv run python kmer_sphere_v15e_scanner_matched_pair.py
uv run python kmer_sphere_v16_unselected_genome.py --prepare-contract
uv run python kmer_sphere_v16_unselected_genome.py --build-markers
uv run python kmer_sphere_v16_unselected_genome.py
uv run python kmer_sphere_v17_robustness_envelope.py --prepare-contract
uv run python kmer_sphere_v17_robustness_envelope.py --development-only
uv run python kmer_sphere_v17_robustness_envelope.py
uv run python kmer_sphere_v18_blind_validation.py --prepare-panel
uv run python kmer_sphere_v18_blind_validation.py --materialize-blind
uv run python kmer_sphere_v18_blind_validation.py --scan-blind
uv run python kmer_sphere_v18_blind_validation.py --reveal
```

Run these commands from the repository root.

Inputs:

- `data/GCF_025151535.1_genomic.fna.gz`: complete *Segatella copri*
  DSM 18205 chromosome from NCBI RefSeq.

Outputs:

- `data/segatella_synthetic_haplotypes.fasta`
- `data/segatella_mix_R1.fastq.gz`
- `data/segatella_mix_R2.fastq.gz`
- `results/branch_pilot.png`
- `results/random_mix_manifold.png`
- `results/sensitivity.png`
- `results/vectorizer_umap.png`
- `results/vectorizer_metrics.png`
- `results/summary.json`
- `results/sensitivity.json`
- `results/vectorizer_comparison.json`
- `results/whole_genome_benchmark.json`
- `results/whole_genome_metrics.png`
- `results/whole_genome_umap.png`
- `results/flow_band_validation.json`
- `results/flow_band_statistics.json`
- `results/flow_band_metrics.png`
- `results/flow_band_conditions.png`
- `results/flow_band_example.png`
- `results/linkage_diffusion_validation.json`
- `results/linkage_diffusion_metrics.png`
- `results/linkage_diffusion_resources.json`
- `results/unitig_bubble_v2_validation.json`
- `results/unitig_bubble_v2_metrics.png`
- `results/unitig_bubble_v2_matrix_summary.json`
- `results/unitig_bubble_v2_matrix.png`
- `results/unitig_bubble_v2_resources.json`
- `results/kmer_sphere_quick_test.json`
- `results/kmer_sphere_quick_test.png`
- `results/kmer_sphere_resources.json`
- `results/kmer_sphere_v3_panel.json`
- `results/kmer_sphere_v3_quick.json`
- `results/kmer_sphere_v3_heldout.json`
- `results/kmer_sphere_v3_summary.json`
- `results/kmer_sphere_v3_summary.png`
- `results/kmer_sphere_v3_summary.pdf`
- `results/kmer_sphere_v4_panel.json`
- `results/kmer_sphere_v4_development.json`
- `results/kmer_sphere_v4_development_candidates.json.gz`
- `results/kmer_sphere_v4_selection.json`
- `results/kmer_sphere_v4_heldout.json`
- `results/kmer_sphere_v4_heldout_candidates.json.gz`
- `results/kmer_sphere_v4_paralog_diagnostic.json`
- `results/kmer_sphere_v4_paralog_diagnostic_candidates.json.gz`
- `results/kmer_sphere_v4_summary.json`
- `results/kmer_sphere_v4_summary.png`
- `results/kmer_sphere_v4_summary.pdf`
- `results/kmer_sphere_v5_panel.json`
- `results/kmer_sphere_v5_development.json`
- `results/kmer_sphere_v5_development_candidates.json.gz`
- `results/kmer_sphere_v5_heldout.json`
- `results/kmer_sphere_v5_heldout_candidates.json.gz`
- `results/kmer_sphere_v5_summary.json`
- `results/kmer_sphere_v5_summary.png`
- `results/kmer_sphere_v5_summary.pdf`
- `results/kmer_sphere_v6_identity_anchor_panel.json`
- `results/kmer_sphere_v6_identity_anchor_audit.json`
- `results/kmer_sphere_v6_identity_anchor_tables.json.gz`
- `results/kmer_sphere_v6_identity_anchor_tree.nwk`
- `results/kmer_sphere_v6_identity_anchor_summary.png`
- `results/kmer_sphere_v6b_identity_scope_panel.json`
- `results/kmer_sphere_v6b_identity_scope_sequence_manifest.json`
- `results/kmer_sphere_v6b_identity_scope_audit.json`
- `results/kmer_sphere_v6b_identity_scope_tables.json.gz`
- `results/kmer_sphere_v6b_identity_scope_summary.png`
- `results/kmer_sphere_v7_neighborhood_panel.json`
- `results/kmer_sphere_v7_neighborhood_audit.json`
- `results/kmer_sphere_v7_neighborhood_tables.json.gz`
- `results/kmer_sphere_v7_neighborhood_graph.graphml`
- `results/kmer_sphere_v7_neighborhood_summary.png`
- `results/kmer_sphere_v8_read_panel.json`
- `results/kmer_sphere_v8_read_validation.json`
- `results/kmer_sphere_v8_read_summary.png`
- `results/kmer_sphere_v8b_aggregation_panel.json`
- `results/kmer_sphere_v8b_development.json`
- `results/kmer_sphere_v8b_selection.json`
- `results/kmer_sphere_v8b_heldout.json`
- `results/kmer_sphere_v8b_summary.png`
- `results/kmer_sphere_v9_fastq_panel.json`
- `results/kmer_sphere_v9_fastq_audit.json`
- `results/kmer_sphere_v9_fastq_summary.png`
- `results/kmer_sphere_v10_catalog_manifest.json`
- `results/kmer_sphere_v10_panel.json`
- `results/kmer_sphere_v10_validation.json`
- `results/kmer_sphere_v10_summary.png`
- `results/kmer_sphere_v11_panel.json`
- `results/kmer_sphere_v11_validation.json`
- `results/kmer_sphere_v11_summary.png`
- `results/kmer_sphere_v11_summary.pdf`
- `results/kmer_sphere_v11_breadth.png`
- `results/kmer_sphere_v11_breadth.pdf`
- `results/kmer_sphere_v12a_contract.json`
- `results/kmer_sphere_v12a_sra_raw.json.gz`
- `results/kmer_sphere_v12a_metadata_audit.json`
- `results/kmer_sphere_v12a2_contract.json`
- `results/kmer_sphere_v12a2_ena_raw.json.gz`
- `results/kmer_sphere_v12a2_recovery.json`
- `results/kmer_sphere_v12a2_acquisition_spec.json`
- `results/kmer_sphere_v12a3_panel.json`
- `results/kmer_sphere_v12a3_identity.json`
- `results/kmer_sphere_v15b_flank_contract.json`
- `results/kmer_sphere_v15b_flank_markers.json.gz`
- `results/kmer_sphere_v15b_development.json`
- `results/kmer_sphere_v15b_selection.json`
- `results/kmer_sphere_v15b_heldout.json`
- `results/kmer_sphere_v15b_flank_summary.png`
- `results/kmer_sphere_v15c_continuity_decoy_contract.json`
- `results/kmer_sphere_v15c_continuity_decoy_validation.json`
- `results/kmer_sphere_v15c_continuity_decoy_summary.png`
- `results/kmer_sphere_v15d_materialized_pair_panel.json`
- `results/kmer_sphere_v15d_materialized_pair_inventory.json.gz`
- `results/kmer_sphere_v15d_materialized_pair_contract.json`
- `results/kmer_sphere_v15d_materialized_pair_validation.json`
- `results/kmer_sphere_v15d_materialized_pair_summary.png`
- `results/kmer_sphere_v15e_scanner_matched_pair_panel.json`
- `results/kmer_sphere_v15e_scanner_matched_pair_inventory.json.gz`
- `results/kmer_sphere_v15e_scanner_matched_pair_contract.json`
- `results/kmer_sphere_v15e_scanner_matched_pair_validation.json`
- `results/kmer_sphere_v15e_scanner_matched_pair_summary.png`
- `results/kmer_sphere_v16_unselected_genome_contract.json`
- `results/kmer_sphere_v16_flank_marker_contract.json`
- `results/kmer_sphere_v16_flank_markers.json.gz`
- `results/kmer_sphere_v16_unselected_genome_validation.json`
- `results/kmer_sphere_v16_unselected_genome_summary.png`
- `results/kmer_sphere_v17_robustness_contract.json`
- `results/kmer_sphere_v17_robustness_development.json.gz`
- `results/kmer_sphere_v17_envelope_selection.json`
- `results/kmer_sphere_v17_robustness_validation.json.gz`
- `results/kmer_sphere_v17_robustness_summary.json`
- `results/kmer_sphere_v17_robustness_summary.png`
- `results/kmer_sphere_v18_blind_panel.json`
- `results/kmer_sphere_v18_truth_commitment.json`
- `results/kmer_sphere_v18_blind_signatures.json.gz`
- `results/kmer_sphere_v18_blind_scan_contract.json`
- `results/kmer_sphere_v18_blind_calls.json`
- `results/kmer_sphere_v18_revealed_truth.json`
- `results/kmer_sphere_v18_blind_validation.json`
- `results/kmer_sphere_v18_blind_validation_summary.png`

The quantitative conclusions from the pilot are summarized in
[`docs/pilot-findings.md`](docs/pilot-findings.md).
The natural-isolate whole-genome results are summarized in
[`docs/whole-genome-findings.md`](docs/whole-genome-findings.md).
The local density/bandwidth/flow validation is summarized in
[`docs/flow-band-findings.md`](docs/flow-band-findings.md).
The linkage-aware diffusion validation is summarized in
[`docs/linkage-diffusion-findings.md`](docs/linkage-diffusion-findings.md).
The local unitig/bubble v2 validation is summarized in
[`docs/unitig-bubble-v2-findings.md`](docs/unitig-bubble-v2-findings.md).
The fixed-state k-mer sphere quick test is summarized in
[`docs/kmer-sphere-quick-test-findings.md`](docs/kmer-sphere-quick-test-findings.md).
The no-coordinate whole-genome k-mer sphere v3 validation is summarized in
[`docs/kmer-sphere-v3-findings.md`](docs/kmer-sphere-v3-findings.md).
The frozen global branch-identifiability v4 design is specified in
[`docs/kmer-sphere-v4-preregistration.md`](docs/kmer-sphere-v4-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v4-findings.md`](docs/kmer-sphere-v4-findings.md).
The frozen candidate-path v5 design is specified in
[`docs/kmer-sphere-v5-preregistration.md`](docs/kmer-sphere-v5-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v5-findings.md`](docs/kmer-sphere-v5-findings.md).
The frozen v6 identity-anchor feasibility design is specified in
[`docs/kmer-sphere-v6-identity-anchor-preregistration.md`](docs/kmer-sphere-v6-identity-anchor-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v6-identity-anchor-findings.md`](docs/kmer-sphere-v6-identity-anchor-findings.md).
The frozen v6b nearest-neighbor identity-scope design is specified in
[`docs/kmer-sphere-v6b-identity-scope-preregistration.md`](docs/kmer-sphere-v6b-identity-scope-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v6b-identity-scope-findings.md`](docs/kmer-sphere-v6b-identity-scope-findings.md).
The frozen v7 quality-aware neighborhood-edge design is specified in
[`docs/kmer-sphere-v7-neighborhood-preregistration.md`](docs/kmer-sphere-v7-neighborhood-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v7-neighborhood-findings.md`](docs/kmer-sphere-v7-neighborhood-findings.md).
The frozen v8 neighborhood-labelled paired-fragment design is specified in
[`docs/kmer-sphere-v8-read-preregistration.md`](docs/kmer-sphere-v8-read-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v8-read-findings.md`](docs/kmer-sphere-v8-read-findings.md).
The frozen v8b sparse cross-anchor aggregation design is specified in
[`docs/kmer-sphere-v8b-aggregation-preregistration.md`](docs/kmer-sphere-v8b-aggregation-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v8b-aggregation-findings.md`](docs/kmer-sphere-v8b-aggregation-findings.md).
The frozen v9 materialized FASTQ equivalence design is specified in
[`docs/kmer-sphere-v9-fastq-preregistration.md`](docs/kmer-sphere-v9-fastq-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v9-fastq-findings.md`](docs/kmer-sphere-v9-fastq-findings.md).
The frozen v10 full-depth and catalog-delta design is specified in
[`docs/kmer-sphere-v10-preregistration.md`](docs/kmer-sphere-v10-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v10-findings.md`](docs/kmer-sphere-v10-findings.md).
The frozen v11 independent-oracle and full-depth breadth design is specified in
[`docs/kmer-sphere-v11-preregistration.md`](docs/kmer-sphere-v11-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v11-findings.md`](docs/kmer-sphere-v11-findings.md).
The frozen v12a empirical-FASTQ metadata audit is specified in
[`docs/kmer-sphere-v12a-preregistration.md`](docs/kmer-sphere-v12a-preregistration.md).
Its completed availability findings are summarized in
[`docs/kmer-sphere-v12a-findings.md`](docs/kmer-sphere-v12a-findings.md).
The exact-BioSample recovery extension is specified and reported in
[`docs/kmer-sphere-v12a2-preregistration.md`](docs/kmer-sphere-v12a2-preregistration.md)
and [`docs/kmer-sphere-v12a2-findings.md`](docs/kmer-sphere-v12a2-findings.md).
The frozen strain-alias identity adjudication is specified in
[`docs/kmer-sphere-v12a3-preregistration.md`](docs/kmer-sphere-v12a3-preregistration.md).
Its completed findings are summarized in
[`docs/kmer-sphere-v12a3-findings.md`](docs/kmer-sphere-v12a3-findings.md).

This remains a mechanism research project, not a validated strain caller.
Flow–Band v1 produced highly specific local branch calls on held-out genomic
windows but failed its pre-registered sensitivity and flow-error criteria.
Linkage-aware diffusion improved difficult-condition detection from 1/6 to
4/6 libraries while preserving specificity, but failed its frozen recall and
continuity gates. Unitig–Bubble v2 then passed all nine frozen local-branch
criteria and advanced to the full stress matrix. Its result applies to reads
already isolated into homologous 2 kb loci; whole-genome candidate-locus
discovery remained the next unresolved stage. K-mer sphere v3 then showed
that external-minimizer and independently trained global-unitig frontends can
recover those local branches from complete ungrouped libraries, but the
frozen caller produced 26--61 false bubbles per callable megabase in
single-strain controls and failed all high-error stress sample calls.
Accordingly, the frozen gate rejected panel expansion. The next unresolved
stage is global branch identifiability and repeat/copy-number suppression,
not merely projecting sparse reads into a denser space. K-mer sphere v4
tested copy compatibility, two-flank fragment linkage, error consistency,
and cross-locus co-abundance in a full factorial. Its selected `F` module
retained 59/60 and 58/60 standard-positive truth branches, but called every
standard and stress single-strain library positive. More aggressive filters
reduced false branches only by discarding too many true branches, so v4 also
rejected panel expansion. K-mer sphere v5 then tested multi-site fragment
phase, complete-path localization, explicit error likelihood, and local mass
conservation in a full factorial. Development selected multi-event phase `P`.
Its held-out phase permutation produced zero calls, confirming that fragment
phase carries information beyond local k-mer density. However, `P` still
called every standard single-strain library, failed the paralog or clustered-
error control depending on frontend, and called both heterogeneous-abundance
controls. All stress-positive samples were called, but only 4/26 and 6/26
recoverable target paths were retained. V5 therefore also rejected panel
expansion. The unresolved stage is strain identity: local phased path presence
must be tied to a unique, copy-aware phylogenetic branch or left unidentified.
The v6 finite-panel audit then screened 129 source-blocked RefSeq assemblies.
HDE04 retained 131 and HDE06 retained 51 independent two-island, copy-aware
anchors after external challenge, demonstrating substantial coordinate-level
identity information. The frozen audit nevertheless failed: HDE06 anchor
survival was 69.9% rather than 80%, driven mainly by the previously unseen
near neighbor 1A8_2, and neither target met the preregistered three-island
redundancy rule. The guide tree also showed that HDE04 and HDE06 are not each
other's nearest strains. Caller implementation is therefore deferred until a
new audit tests the actual HDE04--Ncuspy 516 and HDE06--1A8_2 terminal edges or
selects the coarser identifiable clade.

V6b then opened five previously uninspected catalog-delta assemblies and 157
fragmented assemblies as presence-only invalidators. All four terminal genomes
still retained 48--95 independent exact anchors, but only 28.4--43.5% of the
reference-selected anchors survived the expanded panel. Neither the terminal
nor two-member pair-clade scope passed for HDE06--1A8_2 or HDE04--Ncuspy 516.
Sketch diagnostics showed why: Y7XP is closer to HDE06 than 1A8_2 under the v6
distance, and MGYG-HGUT-03697 is closer to HDE04 than Ncuspy 516. The old
100-contig eligibility threshold had truncated neighbor discovery. Read-caller
development remains deferred until a larger, assembly-quality-aware
neighborhood edge is frozen and audited.

V7 removed the contig-count exclusion and built a CheckM-aware distance graph
from all 292 current 3--5 Mb RefSeq assemblies. It froze a five-member HDE06
neighborhood and a 46-member HDE04 neighborhood before exact marker scanning.
Neighborhood markers had to be single-copy in at least 80% of members, span at
least three submitter cohorts, and be absent outside the edge. HDE06 retained
141/142 independent anchors after low-completeness presence-only challenge;
HDE04 retained 108/108. Both frozen gates passed. The project may now advance
to a neighborhood-labelled read feasibility experiment, but terminal strain
labels and open-set validation remain unsupported.

V8 then tested 102 complete whole-genome library units using Poisson-thinned
paired-fragment simulation and exact two-island signatures from all 249 v7
anchors. Standard 3x and high-error 3x sensitivity were 100% for both
neighborhoods; all six dual positives passed, all source cohorts were covered,
and HDE04/HDE06 produced zero false calls in 47/78 absent-label libraries.
The complete frozen gate nevertheless failed because HDE04 0.5x sensitivity
was 7/14 (50%) rather than 70%; HDE06 reached 4/5 (80%). Failed low-abundance
libraries contained phased reads across many distinct anchors but rarely two
reads at the same anchor. Full FASTQ implementation remains deferred until a
new sparse cross-anchor aggregation audit passes held-out controls.

V8b froze 27 sparse aggregation candidates before replaying v8 as development
data, then locked `sparse_o8_t8_c050` before opening 108 independent-seed
held-out libraries. The rule pools exact phased fragments across at least eight
identity anchors while limiting single-anchor concentration. It recovered all
19 low-abundance neighborhood members, all standard and high-error members,
and all six dual positives, with zero false calls for either absent label and
zero calls across 18 concentration/phase controls. Every frozen gate passed,
so the next authorized experiment is a small materialized FASTQ equivalence
audit—not a broader strain-identity or abundance claim.

V9 then materialized 19 paired gzip FASTQ libraries from shared seeded
fragment manifests. Manifest-oracle and FASTQ paths agreed on all 4,731
library-by-anchor counts, all pair totals and all calls. Eight-anchor sparse
bands called correctly while one- and two-anchor high-mass controls abstained.
The pipeline-scale audit passed every gate and authorizes full-depth FASTQ plus
fresh catalog-delta validation; it does not itself add biological replication.

V10 restored approximately 10x materialized depth for eight biological
sentinels. Both 0.5x, both standard, both high-error, the dual-positive and the
background library returned exactly their expected calls; all 3,486 anchor
counts matched the manifest oracle. The full-depth stage passed. However, the
metadata-first current RefSeq snapshot contained zero newly eligible
accessions relative to v7, so the catalog/open-world endpoint was correctly
recorded as not evaluable and no open-world claim was authorized.

V11 independently decoded the frozen canonical 31-mers and scanned the 19 V9
FASTQ libraries with a DNA-string Aho--Corasick oracle. All 4,731
library-by-anchor counts and all calls matched the numeric production path.
It then expanded approximately 10x materialized low-abundance testing to all
19 frozen neighborhood representatives: 19/19 representatives and all source
cohorts called, four nearest-outside controls returned their exact truth, and
neither label produced an absent-label false call. This closes the shared-
scanner and frozen-panel breadth risks, but the panel is not external and the
temporal catalog delta remains empty; empirical or future-catalog validation,
not an open-world claim, is the next authorized step.

V12a then froze a 22-BioSample metadata-only retrieval contract before querying
NCBI SRA. All 14 returned UIDs and experiment packages reconciled, but only
five runs met the paired Illumina WGS, read-length and 20x criteria: four HDE04
units and the exact DSM 18205 background. No HDE06 unit was eligible and the
outside-both control was WGA rather than WGS. The balanced empirical V12b panel
is therefore not authorized. The result is a public-data availability stop,
not a caller failure, and no reads were downloaded or scanned.

V12a2 independently queried ENA by exact NCBI BioSample across all five frozen
HDE06 members and 20 newly ranked outside-both candidates. It recovered four
eligible outside controls but still zero exact-BioSample HDE06 WGS units. A
separately preregistered V12a3 identity audit then tested paired Illumina WGS
found under the same Y7FG and Y7XP strain names but different BioSamples. Both
aliases were unique best matches to their declared frozen assemblies
(21-mer containment 0.9010 and 0.8975; next-best margins 0.4369 and 0.4380),
and the exact outside control also passed (0.8725, margin 0.7342); all three
covered 100/100 assembly bins. The missing empirical strata are therefore
recovered with alias provenance retained, authorizing a consolidated V12b
caller validation but still no open-world claim.

V12b then froze a six-unit empirical panel and 38-library blocked depth design
before downloading the remaining FASTQs or running the caller. All 12 source
files, 31,799,927 parsed source pairs, 4,349,758 selected/materialized pair
events and 38 library manifests reconciled. The unchanged
`sparse_o8_t8_c050` caller detected every biological unit in all three 1.0x and
all three 0.5x technical downsamplings; the exploratory 0.25x arm called 11/12,
with one F3-7 replicate falling to five occupied anchors and five phased
fragments. There were zero absent-label calls in 40 opportunities, including
both 10x empirical controls, and the independent string oracle matched all
9,462 library-by-anchor counts. All closed-panel gates pass, authorizing a
broader empirical specificity/titration stage but not terminal-strain or
open-world claims. See `docs/kmer-sphere-v12b-findings.md`.

V13a then froze a 127-assembly external-panel universe before querying ENA:
42 current HDE04 members, five HDE06 members, 40 nearest outside-both and 40
distance-spanning backgrounds. The server count and all 159 returned paired
Illumina WGS rows reconciled. Twenty new exact-BioSample HDE04 units across
three studies and ten new exact near-boundary units are available. In contrast,
there are zero new exact or provisional-alias HDE06 units, and all three new
distance-spanning backgrounds come from one study. Three preregistered
biological-replication/provenance gates therefore fail and V13b is not yet
authorized. This is a public-panel availability result; no new reads were
downloaded and the locked signatures/caller were not run or changed. The next
step is targeted acquisition of three new HDE06 units across two studies plus
an independent-study background, followed by the same metadata gate. See
`docs/kmer-sphere-v13a-findings.md`.

V13a2--V13a5 then performed a count-reconciled public-data recovery without
using or tuning the locked caller. Exact BioSample and exhaustive normalized
alias searches recovered an independent-study outside-both background but no
HDE06. A frozen 103-run whole-genome read screen found twelve exploratory
HDE06-directed runs in PRJNA217052; complete reads for the top three were
downloaded and matched ENA byte, MD5, pair-ID and pair-count provenance. All
three de novo assemblies are usable 4.32--4.52 Mb drafts and fall inside the
frozen HDE06 edge (d06 0.4707--0.4744; d04 0.8621--0.8650). The HDE06 unit-count
and independent-background gates now pass. V13b remains blocked only because
all three HDE06 units are from one study; the minimum remaining acquisition is
one HDE06 unit from a different study. See
`docs/kmer-sphere-v13-data-recovery-findings.md`.

V13a6 then exhaustively expanded the search to the taxonomic subtree, NCBI SRA
taxonomy expansion, current/historical species names and a refreshed 1,156-row
assembly snapshot. The reconciled repository union grew from 159 to 169 runs:
ten new BioSamples across four independent studies. All ten were screened with
50,000 synchronized read pairs; every global-best reference was strict
outside-both, best-HDE06 coverage was only 0.035--0.087 and all HDE06 margins
were negative. This included the newly public NCBI-only `SRR37351042`, whose
371 MB SRA object matched NCBI's byte count and MD5. No new independent-study
HDE06 was found, so V13b remains blocked and the remaining need is unchanged.
See `docs/kmer-sphere-v13a6-independent-study-search-findings.md`.

V14 replaced the unavailable cross-study HDE06 read stratum with a controlled
multi-genome synthetic benchmark.  It froze 22 fold-specific signatures before
opening 540 libraries and removed each test genome from both neighborhood
support and outside-panel exclusion.  All four non-reference HDE06 members,
eight submitter-diverse HDE04 members and eight strict outside genomes were
independent biological holdouts; the exact HDE04/HDE06 references were only
process controls.  The locked `sparse_o8_t8_c050` rule detected all held-out
genomes from 0.5x in both clean and 10x opposite-neighborhood contexts, with
descriptive minimum reliable depths of 0.25x for HDE04, 0.25x for clean HDE06
and 0.5x for challenged HDE06.  Neither label was called in 24 strict-negative
libraries or 72 zero-target fold libraries.  Effective band width expanded
smoothly with depth, supporting projection onto distributed local branch
anchors.  The complete frozen gate passed, authorizing a separately frozen
flank-aware/materialized-read validation but not terminal-strain or open-world
claims.  See `docs/kmer-sphere-v14-genome-holdout-findings.md`.

V15a then transported selected leakage-free V14 folds through 136 explicitly
materialized gzip PE150 libraries containing 17,722,042 read pairs.  All
manifest and parsed pair totals, fold-specific anchor counts, band metrics and
calls matched exactly; a complete second disk scan again reproduced every
count with 0.444 GB peak RSS.  The materialized caller agreed with 102/106
frozen V14 robust-call/abstain predictions.  All four disagreements were 0.25x
abstentions with only three to seven occupied anchors, demonstrating stochastic
movement near the locked eight-anchor boundary rather than cross-neighborhood
confusion.  All selected genomes called in both seeds at 0.5x in clean and 10x
opposite-neighborhood contexts; 32 zero-target and eight strict-negative
libraries remained silent for the absent target.  Every frozen gate passed,
authorizing a separately frozen flank-aware V15b while leaving terminal-strain
and open-world claims unsupported.  See
`docs/kmer-sphere-v15a-materialized-holdout-findings.md`.

V15b then froze a genome-stratified 68/68 development/heldout split and built
fold-specific shared markers in the immediate left and right flanks of each V14
branch anchor without using the test genome.  The selected composite rule raised
heldout 0.25x target calls from 11/16 to 14/16, retained 16/16 at 0.5x and made
no calls in zero-depth or strict-negative controls; all 136 baseline branch
vectors exactly reproduced V15a.  However, a matched branch-only six-anchor
ablation also scored 14/16 at heldout 0.25x.  Flanks vetoed only one asymmetric
true-positive 0.1x call, so their independent value is not established and the
locked eight-anchor caller/0.5x operating point remain unchanged.  See
`docs/kmer-sphere-v15b-flank-continuity-findings.md`.

V15c then isolated pair topology in 24 independently seeded anchor-set blocks.
Matched branch relaxation called all 120 six/seven-anchor synthetic libraries;
the flank composite rejected all 96 anchor-only, one-sided or balanced-but-
unlinked constructs and retained all 24 balanced same-pair controls.  The
strongest comparison preserved both branch and flank sequence density while
changing only whether they occupied the same read pair, proving that the feature
uses pair-level continuity rather than library-wide flank density.  Because these
are controlled mechanism constructs rather than natural genomes, the production
caller remains unchanged.  See
`docs/kmer-sphere-v15c-continuity-decoy-findings.md`.

V15d then attempted to transport the V15c mate-perturbation mechanism into the
16 heldout V15a 0.5x gzip FASTQs.  It preregistered a strict eligibility rule:
the complete branch had to phase in one mate and the left/right side-flank link
had to come exclusively from the opposite mate.  Scanning 2,116,608 pairs found
137 eligible anchor/side opportunities, but only 12/16 source FASTQs supplied
six distinct anchors balanced three per side.  The frozen 16/16 feasibility gate
therefore failed and mate perturbation/caller comparison was not performed.  The
result shows strict cross-mate continuity is not stable at 0.5x and must not be
confused with V15b's broader same-pair link metric.  See
`docs/kmer-sphere-v15d-materialized-pair-challenge-findings.md`.

V15e then tested that broader deployed definition directly.  Scanning the same
2,116,608 pairs recovered 219 exact same-pair candidates spanning at least eight
anchors in every source; all 16/16 FASTQs and all 8/8 genome-by-context cells
supported a frozen six-anchor mate derangement.  Across 16 paired mini-libraries,
branch-only o6/t6 called both intact and deranged arms 8/8, whereas the flank
composite called intact pairs 8/8 and identically composed mate-deranged pairs 0/8.
Complete branch vectors and unordered read multisets matched in every block, with
no absent-label calls.  This closes the V15d definition mismatch and proves the
implemented feature is mate-association-sensitive on materialized reads, but the
outcome-selected construction does not estimate natural accuracy and does not
authorize caller promotion.  See
`docs/kmer-sphere-v15e-scanner-matched-pair-findings.md`.

V16 then evaluated the frozen rules on four previously unseen HDE04 genomes and
four previously unseen strict negatives without selecting reads, pairs, anchors or
libraries by outcome.  All 72 whole-genome libraries and 9,349,202 read pairs
reconciled exactly.  Branch-only o6/t6 and the flank composite made identical target
calls at every depth (6/16 at 0.1x, 15/16 at 0.25x and 16/16 at 0.5x) and both made
zero calls in eight 10x strict-negative libraries.  Because the flank rule rejected
no branch-only false call, its frozen independent-specificity gate failed.  The
production `sparse_o8_t8_c050` architecture remains unchanged and V17 should
characterize that retained caller rather than tune flank thresholds.  See
`docs/kmer-sphere-v16-unselected-genome-findings.md`.

V17 then froze an operating envelope for the retained production caller across
7,488 factor-grid libraries.  Development selected PE150, depth >=0.5x, error <=2%
and inserts 250/350/500 bp in both background contexts.  The locked envelope then
passed one-time heldout validation: all 288 positive genome/factor cells met the
6/8-seed criterion and 288 strict-negative libraries remained silent.  Every 0.5x
and 1x heldout stress cell achieved 100% genome success, whereas 0.25x ranged from
62.5% to 100% and 0.1x failed throughout.  Inputs outside the confirmed envelope
must therefore abstain as unsupported.  The caller itself remains unchanged and is
authorized to advance to blind validation, not direct production.  See
`docs/kmer-sphere-v17-robustness-envelope-findings.md`.

V18 then froze 27 opaque units and committed all 67 blind-library calls before truth
reveal.  The independent panel passed 8/8 new HDE04 genomes and 16/16 new nearest
outside-neighborhood genomes, with Wilson 95% lower bounds of 0.676 and 0.806.
Public real-read controls called both HDE06 isolates and rejected the outside strain.
All 7,887,540 read pairs, truth commitments and resource gates reconciled, with no
caller or envelope change.  The result authorizes productionization inside the V17
envelope, while retaining limitations from the small panel, wide intervals and lack
of a new independent HDE06 genome.  See
`docs/kmer-sphere-v18-blind-validation-findings.md`.

V21f4j then replaced fixed candidate-versus-candidate scoring with a candidate-free
residual sphere-path pursuit.  It first fit one depth-leading local path as H0 and
added a second path only when independently replicated residual edges formed a
complete entrance-to-exit traversal whose likelihood gain paid a search-complexity
penalty.  On three fixed development examples it recovered the exact alternate
path 3/3, called H1 3/3, and called H1 in 0/3 matched no-targets, while expanding at
most 35,934 graph states and using zero reference candidates.  The frozen pilot did
not pass in full: only 1/3 correct-link gains exceeded broken-link controls because
the prototype deduplicates by fragment but does not yet score joint mate order and
insert geometry.  Two no-targets also abstained before a complete H0 path, so a
broader specificity claim is not authorized.  See
`docs/kmer-sphere-v21f4j-residual-path-pursuit-findings.md`.

V21f4k then isolated the information contributed by physical R1/R2 links.  Path
proposal used a sorted unlinked mate multiset, making major path, residual path and
edge-only gain exactly invariant to pair permutation; all three proposals still
equaled truth with zero reference candidates.  Joint mate order and insert scoring
favored correct links over the fixed broken control in substitution and tandem
blocks, and retained H1 in 2/3 positives with 0/3 no-target H1 calls.  The frozen
pilot failed its complete 3/3 linkage gate because the donor / wide-insert broken
rotation happened to create five plausible fragments with better insert z-scores
than the four correct informative fragments.  This establishes paired reads as
probabilistic sphere-path evidence but not a guarantee against every permutation;
the next test must calibrate correct linkage against a conditional permutation-null
distribution.  See `docs/kmer-sphere-v21f4k-paired-path-decision-findings.md`.

V21f4l then removed the broken/permutation comparison and directly measured how
joint physical-pair likelihood contracts a candidate-free observed sphere-path
frontier. A two-bubble process control fell from 3.00 effective paths to 1.00. The
substitution block fell from 61.05 to 1.00 and donor / gapped-wide from 57.29 to
1.00; in both, truth posterior exceeded 0.9999998 and truth remained rank 1.
Tandem repeat also compressed from 31.10 to 2.21, but probability concentrated on
two paths differing from truth by two bases, moving truth from rank 1 to 12. The
complete gate therefore failed while directly confirming the multi-pair compression
mechanism in 2/3 cases. Attribution indicates same-read path proposal and scoring
overfit repeat-region errors; the next remedy is cross-fitted column generation and
residual-block description length, not a permutation null. See
`docs/kmer-sphere-v21f4l-sphere-corridor-inference-findings.md`.

V21f4m replaces that repeat-specific raw top-1 decision with a DADA2-like event
denoiser, entry/exit-normalized repeat flow, and explicit path equivalence classes.
In the fixed tandem cell, all 72 deviations across 31 non-center paths had exactly
one independent fragment and were rejected; the 32 raw paths collapsed to one
denoised sequence state represented by truth, while the matched no-target remained
silent. Repeat flow correctly stayed uncertain: the 95% copy set was 4--10 and
contained the true five copies, but MAP was 6. Process controls separately verified
unique, bounded, and theoretically multi-explanation outputs. This is a one-locus
mechanism pass, not repeat-caller qualification; multi-locus expansion remains the
next frozen step. See
`docs/kmer-sphere-v21f4m-repeat-state-findings.md`.

V21f4n expands that mechanism to four development genomes, eight new loci, 192
positive cells and 64 matched no-targets spanning repeat copy count, interrupted
topology, depth, insert geometry, quality profile and seed. The frozen experiment
failed qualification: truth-class coverage among completely observable cells was
27/39 in development and 26/48 in internal validation, below 95%. Attribution
localized most loss before denoising: 29/87 completely observable positives never
passed H0/H1 presence, while truth remained in a denoised class in all 58/58 H1
cells and ranked first in 53/58. Specificity stayed 0/64, and all 27 identifiable
perfect-repeat flow states covered the true copy number. Exact duplicate collapse
also exposed an unavoidable FASTQ-only identity boundary: byte-identical reads
cannot be known to be PCR duplicates versus independent molecules without UMI or
physical-coordinate evidence. V21g remains unauthorized; the next development
step is sphere-native, multi-pair residual-block assembly at the presence layer.
See `docs/kmer-sphere-v21f4n-repeat-generalization-findings.md`.

V21f4o replaces per-edge replication at H0/H1 presence with quality-aware
physical-fragment path blocks over the same candidate-free sphere frontier. A
frozen four-cell pilot rescued 3/4 old failures with 0/4 matched no-target H1,
then the full development expansion rescued 9/10, retained all 29/29 previous H1
calls, and kept no-target H1 at 0/32. Eight of nine rescues came from one fragment
carrying 10--39 coherent candidate-specific base events; only one used multiple
specific fragments, so the result supports joint within-fragment path evidence
more strongly than a multi-pair claim. Presence among completely observable
development cells improved from 29/39 to 38/39. The unchanged old denoiser raised
truth-class-top only from 27/39 to 32/39 and exact top remained 25/39, localizing
the next bottleneck to block-aware equivalence-class ranking and representative
selection. Reserved heldout remains sealed and V21g remains unauthorized. See
`docs/kmer-sphere-v21f4o-residual-path-blocks-findings.md`.

V21f4p keeps V21f4o presence frozen and propagates physical-fragment block
evidence into the existing denoised classes. Each class is scored by its strongest
member rather than raw-path multiplicity; its representative is the strongest
observed member, and classes within a fixed 20:1 evidence boundary remain one top
multi-explanation set. The frozen pilot achieved 4/4 top-set truth and 3/4 exact
representatives. Development expansion achieved 9/9 rescue and 29/29 retention
top-set coverage, with exact representatives in 7/9 and 27/29 respectively, while
presence stayed 38/39 and no-target H1 stayed 0/32. Across the 38 H1 cells, truth
was retained in every top set and exact representative recovery rose from 25 to
34; 31 outputs honestly remained multi-explanation. This targeted development
pass authorizes a separately frozen fresh-locus validation, not V21g or production
qualification. See `docs/kmer-sphere-v21f4p-block-aware-classes-findings.md`.

V21f4q prospectively tested that frozen stack on four different public genomes,
eight newly checksum-selected loci, 96 positives and 64 controls. The conjunctive
validation failed: complete-observable genome-locus macro presence and exact
representative rates passed at 0.895 and 0.811, but top-set recovery was 0.832,
one of 32 matched no-targets emitted H1, and one of 16 adversarial systematic-error
controls became false unique. Attribution was sharply localized. Conditional on
H1, top-set truth was 36/38 and exact recovery 35/38; all seven top-set misses had
truth absent from the residual frontier. Six were recovered by a post-hoc wider
beam diagnostic, while one truth path had been selected as H0 and excluded from
the residual identity set. More importantly, all 16 fixed-cycle error controls
triggered H1, showing that three linked changes on one fragment can propose a path
but cannot by themselves prove biological strain presence. V21g remains blocked
and its six reserved genomes remain sealed. See
`docs/kmer-sphere-v21f4q-fresh-validation-findings.md`.

V21f4r then separated path proposal from proof of biological origin. A bounded
fragment-aware sphere portfolio retained all 36 prior truth frontiers, repaired
the H0/H1 label-swap through a symmetric component set, and recovered 3/6 hard
beam-pruned paths, below its frozen 5/6 gate. Artifact-aware presence nevertheless
passed every mechanism control: all 22 prior multi-fragment H1 rows remained H1,
none of 30 old single-fragment evidence rows was promoted on that evidence alone,
and fresh no-target, systematic-error and heterogeneous-chimera H1 counts were
0/16, 0/16 and 0/16. All 16 systematic controls were explicitly retained as
`molecule_or_cycle_ambiguous`. The three proposal misses all saturated the
512-state cap; a post-hoc truth-blind 768-state diagnostic recovered all three at
realized peaks of 597--757, motivating a separately frozen saturation-triggered
adaptive confirmation. V21g remains blocked. See
`docs/kmer-sphere-v21f4r-fragment-aware-frontier-findings.md`.

V21f4s prospectively froze that saturation trigger within the revealed
development stage: run the fragment-aware frontier at 512 states and rerun once
at 768 only when the initial frontier reaches its cap. Only 3/91 instances
triggered expansion; they recovered all three remaining misses, lifting the six
known beam-pruned cases to 6/6 while retaining all 36 prior truth frontiers and
the H0-inclusive component repair. Fresh no-target, systematic-error and chimera
controls remained at 0/16 H1 each, with zero false unique calls. All frozen gates
passed, authorizing a separately frozen fresh-locus validation but not V21g.
See `docs/kmer-sphere-v21f4s-adaptive-frontier-findings.md`.

V21f4t then tested the complete stack on four V21-new genomes and eight fresh
loci. The frozen validation failed one conjunctive gate: unit-macro H1 component
identity was 0.875 versus a 0.95 floor. Attribution showed no incorrect H1
identity calls: all 18 complete-observable H1 calls retained truth, and all seven
H1-bearing units scored 1.0. The eighth unit had two complete-edge cells but both
correctly remained molecule/cycle ambiguous; the frozen aggregator assigned this
undefined conditional identity stratum a zero. Proposal recall was 30/31, H1
coverage 0.548, ambiguity 0.396, and fresh no-target, systematic-error and chimera
H1 counts were 0/32, 0/16 and 0/16. One proposal miss remained absent even under
post-hoc 4096-state widening. V21g therefore remains sealed; the next step is an
evidence-observability/estimand audit rather than weakening presence criteria.
See `docs/kmer-sphere-v21f4t-fresh-locus-validation-findings.md`.

V21f4u separated path-observable from presence-observable truth labels and tested
bounded history preservation at reconverged sphere nodes. On revealed V21f4t
data, three histories per node recovered the known miss, lifted complete-edge
proposal recall from 30/31 to 31/31, lost no prior truth paths, added no false H1
identity, and preserved all artifact controls. A frozen 48-cell fresh-seed
confirmation nevertheless failed proposal recall at 8/9 versus a 0.90 floor; all
other gates passed, including presence-observable H1 coverage 4/5, conditional
component truth 4/4, presence-unobservable H1 0, and no-target/systematic/chimera
H1 counts of 0/8 each. Post-hoc attribution found the fresh miss required at
least six histories; quotas four and five produced a wrong H1 component before
truth entered at six. This motivates local reconvergence-adaptive history
escalation plus a component-stability/search-completeness certificate, not a
larger fixed global beam. V21g remains sealed. See
`docs/kmer-sphere-v21f4u-evidence-observability-findings.md`.

V21f4v replaced the fixed history quota with a truth-blind bounded-stability
certificate. A saturated frontier with observed node reconvergence follows a
frozen 3-to-6-to-8 history schedule; H1 is emitted only when the final two caller
states have the same complete component hash set, otherwise the caller returns
`search_incomplete_ambiguous`. Both revealed proposal misses recovered and were
stable at six/eight histories, improving the revealed V21f4u path-observable
proposal recall from 8/9 to 9/9 without control H1. The frozen 48-cell fresh-seed
confirmation passed all gates: proposal recall 10/10, presence-observable H1
coverage and conditional identity 6/6, and no-target/systematic/chimera H1 0/8
each. However, no fresh cell activated the escalation branch, so the pass proves
non-regression and certificate safety but does not independently replicate
adaptive recovery. A geometry-blocked fresh-locus confirmation is required;
V21g remains sealed. See
`docs/kmer-sphere-v21f4v-adaptive-history-certificate-findings.md`.

V21f4w prospectively selected 16 fresh loci in four genome blocks using a
read-outcome-free sphere geometry score. The predicted-high 6-base repeat stratum
activated history escalation in 3/64 stress draws from three independent loci,
versus 0/64 in the 10-base companion stratum, validating the geometry enrichment.
The frozen confirmation nevertheless failed three gates: only 1/3 escalated cells
was terminally stable, none produced a reportable truth H1, and overall
presence-observable H1 coverage was 15/19 = 0.789 versus 0.80. The certificate
safely suppressed two changing component sets and emitted zero uncertified or
control H1. Post-outcome widening showed one stable H0 plateau through history 16
became a wrong H1 at 24, proving that adjacent-quota stability is not a search
completeness certificate. One presence-observable cell also lacked all truth
edges, establishing `path AND presence` as the exact-identity observability
stratum. The next mechanism must close observed edge/fragment-linkage evidence
classes rather than widen a fixed history quota. V21g remains sealed. See
`docs/kmer-sphere-v21f4w-geometry-blocked-loci-findings.md`.

V21f4x replaced rank/history stability with an exact product-automaton
certificate over observed replicated edges and ordered physical-fragment traces.
On the three revealed adaptive failures, the ranked frontier recovered truth in
only one cell, while the rank-free certificate correctly showed that all three
still admitted multiple complete sphere walks and suppressed exact identity.
Peak certificate state was 128 and six revealed controls emitted no unique
identity. A frozen 56-cell, eight-fresh-locus confirmation emitted zero incorrect
or control unique identities, used no reference candidates, and peaked at 79
states, but failed its prospective sample-size gates: only one high-stratum and
zero companion cells were jointly path- and presence-observable versus at least
two required in each stratum. The mechanism is implemented, but independent
identity validation is underpowered and V21g remains sealed. See
`docs/kmer-sphere-v21f4x-evidence-closure-findings.md`.

V21f4y generalized per-class evidence closure into an exact minimum path-set
cover across all replicated events and physical-fragment linkages.  It fully
enumerates bounded observed-corridor walks without rank pruning, applies ordered
mate anchors and insert compatibility, and finds the smallest path set explaining
all structurally compatible evidence.  A prospective 56-cell, eight-fresh-locus
confirmation passed every gate: 22 positives were jointly path- and
presence-observable, 15/22 had a unique correct path set, 19/22 contained truth
in an optimal witness, and incorrect observable/control unique identities were
0/22 and 0/24. Companion geometry reached 11/12 unique correct versus 4/10 in the
predicted-high tandem-repeat stratum, localizing the remaining ambiguity. An
insert-cutoff ablation was unchanged, so ordered multi-fragment cover—not the
numeric interval threshold—drove this panel's gain. V21g remains sealed. See
`docs/kmer-sphere-v21f4y-joint-path-cover-findings.md`.

V21f4z added a caller-facing uncertainty object for tandem-repeat paths: members
with identical observed event/linkage coverage are reported as one repeat
equivalence class with invariant fraction and variable intervals, while
multi-path minima remain path-set equivalence. A frozen 40-cell, eight-fresh-locus
confirmation passed all gates: high and companion strata each contained five
identity-observable cells, truth belonged to the reported unique/equivalence
class in 9/10, and incorrect/control unique selections were 0/10 and 0/24.
Multiplicity-adjusted depth-band margins split zero multi-member classes in both
development and confirmation, establishing that local depth does not resolve the
remaining copy/order ambiguity in this short-read design. V21g remains sealed.
See `docs/kmer-sphere-v21f4z-repeat-equivalence-findings.md`.

V21f5 then integrated the artifact-aware presence gate with rank-free
unique/repeat-equivalence/path-set identity reporting. A fresh four-genome,
eight-locus confirmation passed every biological and safety endpoint: unit-macro
presence coverage was 0.750, truth-reported recovery 0.786, correct unique
recovery 0.643, with zero incorrect unique, presence-unobservable H1, or control
H1 calls. The frozen result nevertheless failed one capacity gate: one
identity-observable high-repeat cell carried 13 linkage classes against a limit
of 12 and safely abstained. Diagnostic widening recovered a truth-containing
two-path equivalence with only 497 peak states, localizing the remaining defect
to an artificial class-count envelope rather than missing read information.
V21g remains sealed. See
`docs/kmer-sphere-v21f5-integrated-caller-findings.md`.

V21f5a replaced the artificial raw linkage-class cutoff with hard limits on the
actual evidence, enumeration, path-cover, and memory work.  Revealed replay
recovered the known 13-class V21f5 stop as a truth-containing path-set
equivalence at 497 peak states and retained all 54 previously completed calls.
A fresh four-genome/eight-locus confirmation nevertheless failed: its maximum
linkage count was only six, so it did not independently cover the target
mechanism, and one of 23 identity-observable cells emitted a one-base wrong
unique path.  Attribution showed that one singleton physical-fragment linkage
vetoed truth even though 17/21 truth-exclusive edges had 14--15-fragment support,
whereas all 21 wrong-path-exclusive edges were singleton observations.  Removing
that one singleton obligation yielded a safe two-member equivalence.  The next
boundary is therefore a fragment-jackknife/error-background uniqueness
certificate, still using the same short reads.  V21g remains sealed.  See
`docs/kmer-sphere-v21f5a-state-bounded-cover-findings.md`.

V21f5b changed the identity order from “emit unique, then demote under a
jackknife” to “construct an error-aware path/path-set class first, then resolve
it.” Exact minimum covers are unioned across the baseline and every
leave-one-singleton-physical-fragment-out state; depth evidence may emit a
strain or combination only when the same winner is stable in every state.
Revealed replay removed the known V21f5a false unique, retained truth for all
14/14 prior correct unique and 21/21 prior truth-reporting calls, and left 9/14
prior correct unique calls stable. The frozen 56-cell fresh confirmation was
safe but failed three gates: truth was retained in 8/8 observable H1 calls and
incorrect/control unique remained 0, but stable correct unique was only 1/9,
wide-insert identity observability was 3 rather than 4, and one correlated
systematic-cycle-error control passed the upstream presence gate as a ten-member
equivalence. The next boundary is correlated-error likelihood plus conditional
interior-path representation for wide inserts. V21g remains sealed. See
`docs/kmer-sphere-v21f5b-fragment-error-class-findings.md`.

V21f5c added a quality-weighted correlated-error likelihood on the original mate
cycle axis. It decomposes candidate-versus-major placement gain before tandem
repeat realignment can expand a few raw errors into many apparent path events;
one three-cycle window explaining at least half of positive gain suppresses that
candidate from presence H1. Exact V21f5b replay removed the sole systematic
control H1 while retaining 8/8 identity-observable positive H1 and truth reports;
the failed control concentrated at least 75% of gain in one window versus at most
7.39% in targeted positives. A frozen 32-cell new-seed confirmation generalized
the detector to windows beginning at cycles 25, 65, and 105: systematic,
no-target, and chimera H1 were all 0/8, and all four presence-observable positives
retained H1. The confirmation formally failed truth reporting at 3/4 versus 0.80,
but attribution showed the missing truth path was not edge-observable and was not
suppressed by V21f5c; truth was 3/3 in the full path-and-presence-observable
subset. This does not change the frozen failure or open V21g. See
`docs/kmer-sphere-v21f5c-cycle-error-likelihood-findings.md`.

V21f5d implemented the next identity order directly: artifact-eligible H1 reads
are projected as ordered sphere pathlets with paired-insert constraints, then
quality-weighted into a conditional entrance-to-exit sequence language. A
revealed-label mechanism test passed all gates. The 420 bp wide-insert case
recovered compatible geometry after extending observed flanks from 80 bp to
215/207 bp, fixed 58/120 internal positions, and retained truth while leaving 50
unknown and 12 ambiguous positions explicit. The 220 bp overlap case converged
from three fragments to the exact 160 bp truth. Six matched controls emitted no
identity classes. This establishes the representation mechanism but is not a
fresh generalization estimate; proposal-stage H0 misses, coherent enumeration
inside gaps, and indel-length languages remain open. V21g remains sealed. See
`docs/kmer-sphere-v21f5d-conditional-path-classes-findings.md`.

V21f5e made that language a first-class caller identity object and challenged its
dependence on the coordinate scaffold. Two revealed positive read sets were each
reused under original, sparse-substitution, block-swap, and internal-reversal
scaffolds. Sparse changes preserved both language hashes; severe perturbations
only widened the result or forced abstention, with zero wrong exact identities.
The caller reports the original wide case as a conditional path and the overlap
case as one exact truth path. Six matched controls forcibly routed through an
artificial H1 produced zero exact or unique identities, although one systematic
error control correctly exposed the boundary by retaining a non-unique
conditional language. This validates the identity containment contract, not a
replacement for upstream presence control or a fresh performance estimate. V21g
remains sealed. See
`docs/kmer-sphere-v21f5e-unified-conditional-identity-findings.md`.

V21f5f made the equivalence class itself an immutable `PathLanguage` and added an
auditable constraint-plugin kernel. Hard denoised bases, ordered short-read
pathlets, paired-fragment intervals, soft evidence, open/closed-world references,
and long-read pathlets now share one interface. Synthetic contracts established
order-invariant membership/state hashes, idempotent replay, explicit empty-language
conflicts, open-world reference non-exclusion, and safe long-read/reference
conflict handling. Replaying the V21f5d wide and overlap classes through every
order of three plugins preserved 58/120 and 120/120 fixed internal bases,
truth-compatible conditional and exact-truth status, and the V21f5e caller outputs.
This is a behavior-preserving architecture result, not recovery of the remaining
proposal H0 misses; candidate-free residual paired-pathlet discovery is the next
plugin. V21g remains sealed. See
`docs/kmer-sphere-v21f5f-path-language-plugins-findings.md`.

V21f6a added the first candidate-free evidence-discovery plugin for that
language. After subtracting the observed major path, it assembles
coordinate-consistent non-major 21-mer chains only when at least two independent
paired fragments reproduce the chain, at least three base events drive it, and
the support is not concentrated in one raw three-cycle window. The two selected
wide-insert V21f5b H0 misses became truth-compatible 45 bp and 35 bp conditional
path languages; all 24 matched controls emitted zero plugins and zero unique
identities. A secondary revealed audit discovered six more wide-linkage cells,
all truth-compatible. This is a mechanism result, not a fresh performance
estimate; V21g remains sealed. See
`docs/kmer-sphere-v21f6a-residual-pathlet-discovery-findings.md`.

V21f6b prospectively froze that plugin and tested 64 newly generated cells from
four previously unused genomes and eight sequence-only selected loci. The
confirmation formally failed two of thirteen checks. Observable-subset
unit-macro conditional recovery reached the 0.50 gate, all 5/5 emitted positive
languages retained truth, all 48 matched controls remained negative, and no
unique identity was emitted. However, two correct local pathlets occurred
outside the old complete-truth observability label, and the fresh panel contained
no old-stage observable `h0_sufficient` miss, so the preregistered rescue gate was
not exercised. Attribution shows a real estimand mismatch—complete-path and local
pathlet observability are not equivalent—and a real sensitivity limit: four
old-oracle-observable misses had no exact coordinate-replicated 21-mer. The next
development boundary is quality-aware approximate pathlet consensus, followed
by a separate prospective confirmation; V21g remains sealed. See
`docs/kmer-sphere-v21f6b-residual-pathlet-confirmation-findings.md`.

V21f6c implemented denoise as a quality-aware soft likelihood plugin on the
path equivalence class. Instead of correcting reads or requiring exact
major-coordinate 21-mer replication, it aligns independent fragment reads in a
latent relative path coordinate, uses Phred likelihoods and paired-insert
geometry to bound positioned alternatives, and retains an explicit error/null
explanation. All four frozen V21f6b exact-replication misses gained a positive
truth-versus-major soft margin (minimum 169.64), while all 48 matched no-target,
systematic-error, and chimera controls emitted zero factors. Membership never
changed, no hard or unique call was made, and offset overflow now causes explicit
abstention rather than rank pruning. This is revealed development evidence, not
a prospective performance estimate or authorization to open V21g. See
`docs/kmer-sphere-v21f6c-quality-pathlet-denoise-findings.md`.

V21f6d added bounded joint inference over those plugins. Soft factors are grouped
only when their possible sphere-path intervals overlap, solved exactly inside
each local component, and retained as an implicit Cartesian product across
disjoint components. A fixed 2.0 log-weight band per component preserves read
uncertainty and tied offsets; resource overflow causes explicit abstention rather
than ranked-history truncation. All four frozen targets produced correlated
equivalence classes containing truth and excluding major, with only 12–827
placement states examined; all 48 matched controls remained uninformative. The
absolute base marginals fixed zero positions because start uncertainty remains,
so correlated pathlet-plus-offset hypotheses—not a flattened base mask—are the
primary result. This is revealed development and does not harden denoise, call
presence, or open V21g. See
`docs/kmer-sphere-v21f6d-joint-path-equivalence-findings.md`.

V21f6e validated the expected offset-contraction mechanism with five fully
enumerable synthetic cases. Two independent overlapping aperiodic pathlets
collapsed a 25-state Cartesian offset product to one truth-compatible state;
period-4 and period-1 repeats retained 7 and 25 states, respectively. Disjoint
pathlets remained a 25-state implicit product, while incompatible truth/donor
evidence widened to two explicit null-backed explanations instead of forcing a
false fusion. All 65,536 sequences in a small exhaustive contract agreed with
direct likelihood evaluation, and no case used references, rank pruning, or
emitted a unique identity. This establishes overlap compatibility as a real
equivalence-class contraction operation; discovering source-disjoint overlapping
factor covers from actual paired reads is the next boundary. V21g remains sealed.
See `docs/kmer-sphere-v21f6e-offset-contraction-findings.md`.

V21f6f connected that contraction mechanism to ungrouped paired reads. Four
materialized molecules generated six quality-aware pairwise pathlet proposals;
the new exact bounded organizer retained all three maximal two-factor matchings
that used every molecule once and formed connected sphere-path intervals. Every
matching retained truth, excluded major, and reduced its standalone offset state
product to 9.1%–9.4%, without hardening, reference candidates, rank selection,
or a unique call. A three-molecule proposal triangle emitted no independent set,
disjoint path intervals did not combine, and exact duplicates were collapsed
before matching. These alternatives are competing explanations, not independent
votes; unifying their matching-specific path equivalences as an outer union is
the next representation boundary. V21g remains sealed. See
`docs/kmer-sphere-v21f6f-independent-factor-sets-findings.md`.

V21f6g–V21f6i completed the long-path calibration required by #35. The final
caller represents presence as the outer union of every minimum source-disjoint,
overlapping two-factor witness, never sums alternative matching weights, caches
per-molecule placement models, and solves two-factor placement products exactly
with vectorized scoring. On a frozen six-genome development slice it recovered
truth-containing H1 in 55.6% of correct-link cells versus 16.7% with broken
links (+38.9 points), with 0 no-target H1, no resource abstention, 8.22-second
maximum cell time, and 0.347 GiB RSS. This passed every calibration gate and
authorized the one-time V21g reveal. See
`docs/kmer-sphere-v21f6i-vectorized-witness-findings.md`.

V21g then opened the six genome-disjoint reserved genomes exactly once. The
core local caller generalized: complete-observability exact recovery was 86.3%
(minimum genome 77.8%), natural-sampling exact was 79.6%, short and long
no-target rates were 0, nearest-outside target confusion was 0, and chimera H1
was 0. Under the calibrated narrow insert distribution, correct links recovered
50.0% versus 16.7% for broken links (+33.3 points; exact genome-clustered
one-sided p=0.03125). However, gapped-wide inserts reversed the effect (27.8%
versus 38.9%) and produced five explicit resource abstentions. V21g therefore
fails 2 of 21 conjunctive gates: V19 remains the production baseline and V22
remains blocked. The heldout panel is consumed; the next development boundary
is fragment-likelihood-aware wide-insert equivalence, followed by a new
genome-disjoint panel rather than reuse of V21g. See
`docs/kmer-sphere-v21g-heldout-qualification-findings.md`.

V21h formalized every evidence plugin as an independent opinion on one immutable
path-equivalence snapshot followed by a single subset-preserving merge barrier.
All architecture fixtures passed, and a first development replay retained the
narrow +33.3-point pairing gain while changing wide correct-minus-broken to
+5.6 points with zero no-target H1; however, 10/144 arms abstained. Exact state
compression reduced abstentions to one but admitted correct and broken wide
explanations equally (38.9% each) and raised maximum cell time to 27.3 seconds.
The compression is therefore rejected. Stage auditing showed that paired
witnesses currently receive an unconstrained path language, so they still act
as a presence generator rather than only a contraction plugin. V21i / #107 must
first construct a pair-independent path equivalence class from the ungrouped
read multiset. See
`docs/kmer-sphere-v21h-plugin-merge-findings.md`.

V21i–V21i3 then made E0 pair-independent: ungrouped oriented reads define the
observed sphere carrier, replicated non-major edges define local-factor
alternatives, and paired links only contract those alternatives. V21i3 passed
the revealed development replay with 22 truth-observable positive cells, 100%
conditional recovery in that observable subset, zero no-target/chimera H1, and
no resource abstention.

V21i4–V21i6 tested bounded theoretical sphere bridges for one short missing
carrier segment. The mechanism recovered all three targeted 8–21-edge truth
gaps while rejecting a matched 50-edge artifact and all matched no-targets.
However, global and factor-scoped full replays both produced six resource-
unresolved paired arms; factor scoping reduced worst runtime from 52.8 to 22.6
seconds but remained outside the frozen 10-second envelope. Raising the filter
budget to 300k still left two broken arms unresolved. V21i3 therefore remains
the passing development version; the next boundary is provenance-aware
prefix/bridge/suffix state quotienting, not a larger state budget. See
`docs/kmer-sphere-v21i4-v21i6-bounded-bridge-findings.md`.

V21j lifted the carrier to `(relative position, k-mer)` resolution blocks and
introduced late-bound paired pathlet opinions. Its first frozen run exposed one
remaining Cartesian expansion: assigning every tandem-repeat factor edge to a
coordinate produced 8/8 resource abstentions. V21j2 replaced that expansion
with a streaming symbolic factor bit mask and passed the fixed 12-cell mechanism
panel: all 3 predefined positive truths and all 4 former resource-failure truths
were retained under correct links, the 4 resource controls were rejected under
broken links, no matched no-target emitted local H1, and the 50-edge artifact
truth stayed excluded. Maximum stored carrier state was 3,700 and maximum arm
time was 1.57 seconds. This is outcome-informed remediation, so V21i3 remains
the qualified baseline pending a full development replay. See
`docs/kmer-sphere-v21j-v21j2-resolution-late-binding-findings.md`.

V21j3 replayed the resolution-first implementation over all 72 development
cells. It increased exact-truth E0 observability from 22 to 25 and raised narrow
and wide correct recovery to 72.2% and 66.7%, while preserving the V21i3 pairing
margins of +55.6 and +33.3 points. All no-target, chimera, abstention, subset,
runtime, RSS, and stored-state gates passed. One frozen resource gate failed:
repeated feasibility queries accumulated 406,157 visited filter states in the
worst arm, despite a simultaneous path frontier of only 1,195 and a maximum of
4,879 stored carrier objects. V21i3 remains qualified; the next remediation is a
memoized block-relation feasibility automaton that preserves V21j3 membership.
See `docs/kmer-sphere-v21j3-full-development-findings.md`.

V21j4–V21j5 then tested two exact, outcome-informed computational remedies on
the same development replay. Caching complete canonical requirement maps in
V21j4 preserved every decision but reduced the worst arm only from 406,157 to
273,030 visited states, so it failed the frozen 200,000-state gate. V21j5 shared
exact suffix feasibility by `(coordinate-kmer node, bridge-used flag, factor
mask, remaining requirements)`. It again preserved every V21j3 decision and all
functional/safety summaries while reducing the worst arm to 50,986 states
(-87.4%), with no resource abstention, path materialization, rank pruning, or
reference candidates. All frozen V21j5 gates pass. The computational boundary
is resolved on development data; V21j5 now requires a new genome-disjoint
qualification and is not itself independent validation. See
`docs/kmer-sphere-v21j4-v21j5-feasibility-sharing-findings.md`.

V21k then ran V21j5 once on six complete RefSeq genomes outside every historical
95% ANI cluster. The pre-outcome contract was published before replay. The
computational result generalized: maximum unique suffix states were 43,715,
stored carrier objects 4,703, with zero resource abstention and all resource
gates passing. Functional qualification failed 7 of 26 gates. E0 truth breadth
fell to 22/36 positive cells, narrow correct-minus-broken recovery was +38.9
points, wide was +22.2 points, and two wide no-target cells emitted local H1.
Post hoc attribution showed that each false H1 was a 21-edge single-base-error
bubble repeated in exactly two independent Q27 reads. V21j5 therefore resolves
the state-sharing boundary but is not yet genome-disjoint functionally
qualified. The next development boundary is a non-path-creating denoise opinion
plus a separate E0 observability audit. See
`docs/kmer-sphere-v21k-genome-disjoint-qualification-findings.md`.

V21l implements that denoise boundary as joint error-versus-minor-path inference,
not destructive read cleanup. On a frozen seven-case mechanism panel, isolated
Q27 7:2 bubbles—including the two V21k false H1 mechanisms and an evidence-matched
true SNP—remained unresolved and emitted no presence. Three bubbles linked by
the same molecules produced +14.22 log evidence for a biological path; two
distant bubbles linked by two paired observations produced +6.56; matched
unlinked bubbles produced no presence; and a Q10 bubble was error-favoring at
-12.57. Every invariant gate passed with no path creation, candidate enumeration,
or rank pruning. This authorizes development-only merge-barrier integration,
followed by extraction auditing on real E0 evidence; it does not repair V21k or
qualify the caller. See
`docs/kmer-sphere-v21l-joint-bubble-inference-findings.md`.

V21m connected that likelihood to three frozen real-E0 components. Both V21k
false H1 mechanisms collapsed from 21 correlated edges to one Q27 bubble and
became unresolved without presence. A real *S. aureus* positive produced three
truth-path events and two same-read relations forming one connected component;
compound events were preserved outside the single-base likelihood. All semantic,
invariance, and path-safety checks passed. The frozen audit nevertheless stopped
at 19/21 checks: one unordered provenance set was compared in the wrong list
order, and macOS byte-valued `ru_maxrss` was divided as if it were KiB. Corrected
RSS is 0.378–0.391 GiB, but the failed artifact is retained unchanged. Automatic
continuation is paused pending an audit-only V21m2 decision. See
`docs/kmer-sphere-v21m-real-e0-bubble-extraction-findings.md`.

V21m2 repaired only those two audit representations against a field-for-field
snapshot of the published V21m artifact. All 19 prior passing checks and every
component semantic output remained unchanged. Provenance matched as an exact
two-read set, and platform-corrected RSS was 0.378–0.391 GiB. All eight V21m2
checks passed without rerunning extraction. This authorizes a separately frozen
full development replay, while the original V21m 19/21 artifact remains intact.
See `docs/kmer-sphere-v21m2-audit-representation-repair-findings.md`.

V21n then integrated bubble opinions into the complete 72-cell revealed
development replay. The V21j5 path digest and every path/safety/resource
invariant remained exact, but the presence integration failed 7/29 gates. Thirty
compatible-factor arms abstained, 18/34 baseline recovered arms were lost,
narrow correct recovery fell from 72.2% to 16.7%, and wide fell from 66.7% to
38.9%. The failure is not state explosion: extraction stored at most 24
observation states. Its complete-read assumption is invalid for E0 factors built
from overlapping partial reads. Remediation requires an ordered interval-cover
representation, not a looser threshold or silent pass-through. No new
qualification is authorized. See
`docs/kmer-sphere-v21n-joint-bubble-full-development-findings.md`.

V21o replaced that invalid criterion for linear factors with a symbolic cover of
coordinate-lifted read pathlets. Four frozen 50–70-edge positive factors had no
complete spanning read, yet each formed one complete cover from only 4–7
pathlets, extracted without abstention, and retained at least two distinct read
sources per edge. Removing the three reads crossing one midpoint correctly made
the cover incomplete. Duplicate, order, pair-label, and correct/broken pairing
controls were invariant; both V21m isolated-error controls remained unresolved
without presence. A nonlinear tandem-repeat factor and a synthetic dual-origin
case remained explicit multi-explanation classes without ranking or path
materialization. All 20 gates passed. The next boundary is carrying these
multi-explanation classes through the full development merge without equating a
neutral denoise opinion with either resource failure or biological presence. See
`docs/kmer-sphere-v21o-observed-path-cover-findings.md`.

V21p integrated those covers and explicit neutral multi-explanation opinions
across the full 72-cell development replay. All 37 frozen gates passed. Every one
of V21j5's 34 recovered arms was preserved, with narrow/wide correct recovery of
72.2%/66.7% and correct-minus-broken margins of +55.6/+33.3 points. Compatible-
factor extraction abstentions fell from V21n's 30 to zero; no-target and chimera
H1 remained zero. Seven nonlinear factors exercised neutral passthrough without
creating a factor or path, while both V21m isolated-error controls remained
unresolved without H1. Maximum cover storage was eight pathlets, cell time 3.56
seconds, and RSS 0.481 GiB. No development factor received an active
`biological_path` denoise opinion, so the result establishes non-destructive
integration rather than broad positive denoise classification. A new genome-
disjoint qualification is now required. See
`docs/kmer-sphere-v21p-cover-merge-development-findings.md`.

V21q then opened six new complete RefSeq genomes outside all 298 historical ANI
clusters. Selection, checksums, source loci, and a 72-cell/144-arm design were
frozen before outcomes. The qualification failed 3/44 gates. Overall E0 breadth
was 25/36 and wide correct recovery was 88.9% with a +50.0-point pairing margin;
narrow pairing remained strong (+38.9 points, genome-clustered p=0.03125) but
absolute correct recovery was only 44.4%, below 60%, because just 9/18 narrow
cells were E0-truth observable. Conditional recovery was 8/9 narrow and 16/16
wide. No-target/chimera H1 remained zero. Two correct/broken arms from one
*C. jejuni* tandem-repeat cell abstained: two reads supported the same sphere
factor at different repeat coordinates, so no coordinate had replicated support.
This is a distributed multi-coordinate repeat boundary, not the old complete-
read bug or state explosion; maximum filter state was 99,528, runtime 6.22
seconds, and RSS 0.511 GiB. V21p remains development-passing but unqualified,
and automatic continuation stops for algorithm discussion. See
`docs/kmer-sphere-v21q-genome-disjoint-qualification-findings.md`.

V21r separated that narrow E0 boundary from downstream caller behavior with a
caller-independent common-random-number audit. Across 24 nested technical seeds,
six genomes, 18 loci, and 864 matched cells, all 10 integrity/resource gates
passed, but narrow E0 truth membership was 58.6% versus 78.2% wide. Every genome
favored wide, for a -19.7-point genome-macro contrast and a one-sided exact
sign-flip p of 0.015625. The main cause was factor admission: replicated specific
factors occurred in 60.6% narrow versus 78.9% wide cells, while truth retention
given a factor was 96.6%/99.1%. Thus V21q was not merely an unlucky seed; the
frozen low-depth read placement interacts systematically with the minimum-two-read
E0 rule. No resource alarm occurred. Automatic repeat-equivalence development
remains paused pending a depth-by-geometry discussion. See
`docs/kmer-sphere-v21r-matched-seed-e0-observability-findings.md`.

V21t removes the invalid single-read full-factor requirement at the raw-read
adapter boundary. Every anchor-licensed read placement emits coordinate-lifted
partial pathlets, and compatible pathlets form local covers through exact
overlap or one k-mer-sphere shift. In the frozen revealed-development replay,
all six substitution truths and all 10/10 fully truth-edge-observable truths
were retained; the other eight positive cells each lacked at least one raw
truth edge. Matched-major-only alternate-truth retention was 0/18. All retained
truths used multi-read covers, with at most 19 quotient cover states, 256 K=8
separator entries, 0.016 seconds per cell and 0.332 GiB peak RSS. Construction
remained truth-free and threshold-free, no global path product was materialized,
and the production caller was unchanged. This is a shadow engineering result,
not qualification. See
`docs/kmer-sphere-v21t-raw-read-local-path-cover-findings.md`.

V21u and V21v then added persistent paired-fragment scaffolds and a
molecule-normalized cross-event phase plugin without changing the frozen path
carrier. The unchanged development replay had no alternate fragment spanning
two events, so V21v correctly remained neutral there. V21w supplied the missing
phase-observable positive control: across 96 matched factorial blocks, phased
and unlinked arms had identical marginal reads, while one or four genuinely
spanning molecules improved the exact truth-combination competitor margin by
exactly +1 or +4. All 48 monotonic comparisons and all safety/resource gates
passed; three equal-conflict contexts retained two tied best explanations.
Truth was already rank 1 in every positive arm, so the next boundary is a
misranking-rescue challenge rather than another rank-ceiling replay. See
`docs/kmer-sphere-v21w-phase-observable-findings.md`.

V21x removed that rank ceiling with a matched decoy challenge. Independent
marginal reads ranked the wrong two-event combination first in all 96 blocks,
even though phased and unlinked arms had identical read/quality multisets.
Bounded phase rescued the exact truth in the preregistered 72 blocks and left
the 24 deliberately underpowered blocks at rank 2: four molecules overcame one
Q10 excess decoy read but not two, while eight overcame both. Every margin
equaled `P - E*log(27)` exactly; major-only, equal-conflict, unit-mass,
single-evaluation, local-state, and resource gates all passed. This validates
joint evidence arbitration without a hard presence threshold. The next
boundary is multi-coordinate/repeat quotienting. See
`docs/kmer-sphere-v21x-misranking-rescue-findings.md`.

V21y found and repaired the first multi-coordinate phase quotient defect. V21v
had split one ambiguous molecule into additive coordinate relations, so a
two-copy conjunction could outrank either mutually exclusive placement even
while total molecule mass remained one. V21y now publishes one
placement-conditioned disjunctive factor per molecule and evaluates it by
max/OR inside the existing local placement group. Across three independent
repeat contexts and two technical layouts, asymmetric and symmetric ambiguity
remained explicit, redundant same-direction molecules did not falsely resolve
the copy, and two genuinely opposite-geometry molecules uniquely supported the
both-copy truth. All 25 gates passed; local space was 16, placement assignments
four, queue 11, and V21w/V21x exact results were unchanged. See
`docs/kmer-sphere-v21y-multicoordinate-phase-findings.md`.

V21z froze the first natural-repeat stress audit design for that quotient
semantics (Issue #126): six complete, ANI-cluster-disjoint RefSeq genomes with
one natural same-contig exact-repeat locus each, selected by sequence structure
only before any read outcome exists. The audit then ran the unchanged
V21t -> V21u -> V21y -> local Top-K pipeline on those natural loci and **did
not pass**: four of 26 frozen gates failed. Natural sequence produced extra
non-truth path events on two loci (Psychrobacillus both jitters,
Cutibacterium jitter 0) breaking truth assignment, the opposite-geometry
molecules failed to uniquely resolve the both-copy truth on Chondrinema
(rank 2, three-way tie), and the V21y fixture-derived placement bound was
exceeded on Streptomyces (9 > 4). Three of six loci passed the informative
gate robustly, and all V21w/V21x/V21y regressions stayed exact. The decision is
`stop_for_algorithm_or_resource_review`; V19 remains the released baseline.
See `docs/kmer-sphere-v21z-natural-repeat-findings.md`.

A transparent post-outcome diagnostic subsequently found that the runner had
made realized inserts depend on natural repeat length (`L+90`/`L+80`) instead
of preserving the frozen 210 bp geometry. Correcting read starts only (same
panel, gates, pipeline, arms, and reads per arm) restores observability and
unique informative convergence on all 12 locus/jitter rows. The two surviving
formal failures are secondary fixture-derived contracts: Streptomyces needs 9
placements rather than 4 while absolute resources stay tiny, and natural
carriers do not always make paired-minus-unlinked *total* margin equal exactly
the one-unit phase weight. Core max/OR phase mass remains bounded and single-
evaluated. See `docs/kmer-sphere-v21z-geometry-diagnostic-findings.md`.

V21z.2 re-froze the same audit on six fresh genomes with the runner geometry
made an explicit frozen invariant (every informative molecule realizes insert
210 exactly) and the two non-transferring secondary gates re-derived before
outcomes (a structural placement bound of 18; a decomposed unique-coordinate
check). The clean result is still negative: four of 26 gates fail. Natural
carriers produce internal ambiguity the synthetic fixtures never had —
major-only arms emit alternate events on three loci with zero designed
mutation, Wolbachia and Planococcus lose their truth assignment, and unique
coordinates stay tied on four loci. Per-molecule phase mass and single
evaluation hold everywhere. This is the genuine natural-repeat boundary for
the V21y phase mechanism; V19 remains the released baseline. See
`docs/kmer-sphere-v21z2-natural-repeat-findings.md`.
