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

## Run

```bash
cd prototype
uv sync
uv run python -m unittest
uv run python pilot.py
uv run python sensitivity.py
uv run python compare_vectorizers.py
```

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

The quantitative conclusions from the pilot are summarized in
[`docs/pilot-findings.md`](docs/pilot-findings.md).

This is a mechanism pilot, not a strain caller. A positive result only shows
that a deliberately strong variant tract survives direct read embedding and
produces measurable local branch separation.
