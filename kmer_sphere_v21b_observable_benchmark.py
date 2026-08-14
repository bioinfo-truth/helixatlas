"""Freeze and audit the V21b observability-conditioned benchmark."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from Bio import SeqIO

from helixatlas_path import geometry_summary, simulate_pairs


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/19"
PREREG = Path("docs/kmer-sphere-v21b-observable-benchmark-preregistration.md")
CONTRACT = Path("results/kmer_sphere_v21b_observable_benchmark_contract.json")
AUDIT = Path("results/kmer_sphere_v21b_simulator_audit.json")
V21_CONTRACT = Path("results/kmer_sphere_v21_path_reconstruction_contract.json")
V21_FINDINGS = Path("docs/kmer-sphere-v21-path-reconstruction-findings.md")
V20R_CONTRACT = Path("results/kmer_sphere_v20r_sphere_flow_contract.json")
V19_MANIFEST = Path("release/helixatlas-strain-caller-v1.0.0/release_manifest.json")
SEED = 2026081504
LOCAL_LENGTH = 600
KMER = 21
CONTRACT_SHA256 = "50cfa6f1f6c222c385ba186aaf43d6fd01ca32b5ae565ed9967467cce6937477"

PANEL = (
    ("GCF_009493705.1", "development", "data/ncbi/refseq/bacteria/GCF_009493705.1/GCF_009493705.1_ASM949370v1_genomic.fna.gz"),
    ("GCF_019249765.2", "development", "data/ncbi/refseq/bacteria/GCF_019249765.2/GCF_019249765.2_P4D_genomic.fna.gz"),
    ("GCF_026015265.1", "development", "data/ncbi/refseq/bacteria/GCF_026015265.1/GCF_026015265.1_ASM2601526v1_genomic.fna.gz"),
    ("GCF_032450655.1", "development", "data/ncbi/refseq/bacteria/GCF_032450655.1/GCF_032450655.1_ASM3245065v1_genomic.fna.gz"),
    ("GCF_051861795.1", "development", "data/ncbi/refseq/bacteria/GCF_051861795.1/GCF_051861795.1_ASM5186179v1_genomic.fna.gz"),
    ("GCF_949820605.1", "development", "data/ncbi/refseq/bacteria/GCF_949820605.1/GCF_949820605.1_Prevotella_copri_Bg131_genomic.fna.gz"),
    ("GCF_009494035.1", "reserved_heldout", "data/ncbi/refseq/bacteria/GCF_009494035.1/GCF_009494035.1_ASM949403v1_genomic.fna.gz"),
    ("GCF_024329865.1", "reserved_heldout", "data/ncbi/refseq/bacteria/GCF_024329865.1/GCF_024329865.1_ASM2432986v1_genomic.fna.gz"),
    ("GCF_036938015.1", "reserved_heldout", "data/ncbi/refseq/bacteria/GCF_036938015.1/GCF_036938015.1_ASM3693801v1_genomic.fna.gz"),
    ("GCF_040097505.1", "reserved_heldout", "data/ncbi/refseq/bacteria/GCF_040097505.1/GCF_040097505.1_ASM4009750v1_genomic.fna.gz"),
    ("GCF_052064705.1", "reserved_heldout", "data/ncbi/refseq/bacteria/GCF_052064705.1/GCF_052064705.1_ASM5206470v1_genomic.fna.gz"),
    ("GCF_949820615.1", "reserved_heldout", "data/ncbi/refseq/bacteria/GCF_949820615.1/GCF_949820615.1_Prevotella_copri_Bg2C6_genomic.fna.gz"),
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def text_sha256(value: str) -> str:
    return hashlib.sha256(value.encode("ascii")).hexdigest()


def load_longest(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        records = list(SeqIO.parse(handle, "fasta"))
    if not records:
        raise RuntimeError(f"empty FASTA: {path}")
    return str(max(records, key=lambda row: len(row.seq)).seq).upper()


def mutate(local: str, kind: str, donor: str | None = None) -> tuple[str, dict]:
    if kind == "substitution":
        start, end = 285, 315
        replacement = local[start:end].translate(str.maketrans("ACGT", "CGTA"))
        metadata = {"start": start, "end": end, "operation": "base_cycle"}
    elif kind == "tandem_repeat":
        start, end = 275, 325
        motif = local[245:255]
        replacement = motif * 5
        metadata = {
            "start": start,
            "end": end,
            "operation": "five_copy_local_motif",
            "motif_sha256": text_sha256(motif),
        }
    elif kind == "donor_segment":
        if donor is None or len(donor) != 50:
            raise ValueError("donor_segment requires 50 bases")
        start, end = 275, 325
        replacement = donor
        metadata = {
            "start": start,
            "end": end,
            "operation": "frozen_donor_segment",
            "donor_segment_sha256": text_sha256(donor),
        }
    else:
        raise ValueError(kind)
    alternate = local[:start] + replacement + local[end:]
    if len(alternate) != len(local) or alternate == local:
        raise RuntimeError("invalid alternate construction")
    return alternate, metadata


def choose_loci(sequence: str, accession: str, donor_sequence: str) -> list[dict]:
    local_seed = int.from_bytes(hashlib.sha256(f"{SEED}:{accession}".encode()).digest()[:8], "big")
    rng = np.random.default_rng(local_seed)
    contexts = ("substitution", "tandem_repeat", "donor_segment")
    output = []
    candidates = rng.permutation(np.arange(2000, len(sequence) - 2000, 997))
    for position in candidates:
        if len(output) == len(contexts):
            break
        start = int(position) - LOCAL_LENGTH // 2
        local = sequence[start : start + LOCAL_LENGTH]
        if len(local) != LOCAL_LENGTH or set(local) - set("ACGT"):
            continue
        # These common nodes remain outside every transformed interval
        # (substitution 285:315; repeat/donor 275:325).
        entrance, exit_node = local[250:270], local[330:350]
        if sequence.count(entrance) != 1 or sequence.count(exit_node) != 1:
            continue
        if any(abs(start - row["contig_start"]) < 2000 for row in output):
            continue
        context = contexts[len(output)]
        donor_start = 1000 + (int(position) % (len(donor_sequence) - 2050))
        donor = donor_sequence[donor_start : donor_start + 50] if context == "donor_segment" else None
        if donor is not None and set(donor) - set("ACGT"):
            continue
        alternate, transform = mutate(local, context, donor)
        output.append(
            {
                "locus_id": f"{accession}_{context}",
                "context": context,
                "contig_start": start,
                "local_length": LOCAL_LENGTH,
                "local_sha256": text_sha256(local),
                "alternate_sha256": text_sha256(alternate),
                "entrance_node": entrance,
                "exit_node": exit_node,
                "truth_path_sha256": text_sha256(alternate[250:350]),
                "transform": transform,
            }
        )
    if len(output) != len(contexts):
        raise RuntimeError(f"could not freeze three loci for {accession}")
    return output


def prepare_contract() -> dict:
    v21_accessions = {row["accession"] for row in json.loads(V21_CONTRACT.read_text())["panel"]}
    selected = {accession for accession, _, _ in PANEL}
    if selected & v21_accessions:
        raise RuntimeError(f"V21 genome leakage: {sorted(selected & v21_accessions)}")
    sequences = {}
    for accession, _, raw_path in PANEL:
        path = Path(raw_path)
        if not path.exists():
            raise FileNotFoundError(path)
        sequences[accession] = load_longest(path)
    frozen = []
    split_accessions = {
        split: [accession for accession, row_split, _ in PANEL if row_split == split]
        for split in {row_split for _, row_split, _ in PANEL}
    }
    for accession, split, raw_path in PANEL:
        peers = split_accessions[split]
        donor_accession = peers[(peers.index(accession) + 3) % len(peers)]
        loci = choose_loci(sequences[accession], accession, sequences[donor_accession])
        for locus in loci:
            if locus["context"] == "donor_segment":
                locus["donor_accession"] = donor_accession
        frozen.append(
            {
                "accession": accession,
                "split": split,
                "fasta_path": raw_path,
                "fasta_sha256": sha256(Path(raw_path)),
                "longest_contig_sha256": text_sha256(sequences[accession]),
                "loci": loci,
            }
        )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21b_observability_conditioned_benchmark",
        "status": "frozen_before_solver_remediation_or_outcome_generation",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "source genome; loci, factor cells, and seeds are nested technical observations",
        "leakage_control": {
            "v21_panel_disjoint": True,
            "development_split": "authorized for V21c-V21f model selection",
            "reserved_heldout_split": "sealed until locked V21g qualification",
        },
        "panel": frozen,
        "parameters": {
            "kmer": KMER,
            "local_length": LOCAL_LENGTH,
            "truth_path_start": 250,
            "truth_path_end": 350,
            "read_length": 150,
            "dominant_depth": 10.0,
            "alternate_depths": [0.5, 1.0, 2.0, 4.0],
            "error_rates": [0.002, 0.01],
            "insert_means": [220, 300, 500],
            "insert_sd": 30,
            "minimum_physical_fragment_length": 150,
            "sample_types": ["two_strain", "no_target"],
            "technical_seeds": [2026081505, 2026081506, 2026081507],
        },
        "blocking": [
            "split",
            "source_genome",
            "context",
            "alternate_depth",
            "error_rate",
            "insert_mean",
            "sample_type",
            "technical_seed",
        ],
        "caller_input_excludes": [
            "truth_sequence",
            "truth_edges",
            "truth_edge_observable_fraction",
            "all_truth_edges_observed",
            "source_label",
            "fragment_start",
            "realized_insert",
        ],
        "cell_metadata_schema": {
            "requested_insert_mean": "number",
            "mean_realized_insert": "number|null",
            "minimum_realized_insert": "integer|null",
            "maximum_realized_insert": "integer|null",
            "mean_overlap_bases": "number|null",
            "mean_unsequenced_gap_bases": "number|null",
            "truth_edges": "integer",
            "observed_truth_edges": "integer",
            "truth_edge_observable_fraction": "number",
            "all_truth_edges_observed": "boolean",
        },
        "endpoints": {
            "co_primary_algorithmic": "genome-macro exact recovery conditional on all truth edges observed",
            "co_primary_specificity": "no-target false alternate rate",
            "secondary": [
                "natural-sampling exact recovery",
                "complete-path observability rate",
                "correct-or-abstain outside observable subset",
                "pair gain over broken links in informative cells",
                "edit distance",
                "runtime",
                "peak_rss_gib",
            ],
        },
        "future_v21g_gates": {
            "minimum_complete_observability_exact": 0.80,
            "maximum_no_target_false_alternate_rate": 0.02,
            "minimum_per_genome_exact": "greater_than_zero",
            "pairing_gain": "positive in informative observable cells",
            "context_reporting": "substitution, tandem_repeat, and donor_segment separately",
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V21_CONTRACT): sha256(V21_CONTRACT),
            str(V21_FINDINGS): sha256(V21_FINDINGS),
            str(V20R_CONTRACT): sha256(V20R_CONTRACT),
            str(V19_MANIFEST): sha256(V19_MANIFEST),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def audit_simulator() -> dict:
    if sha256(CONTRACT) != CONTRACT_SHA256:
        raise RuntimeError("frozen V21b contract changed")
    rng = np.random.default_rng(SEED)
    alphabet = np.asarray(list("ACGT"))
    sequence = "".join(rng.choice(alphabet, LOCAL_LENGTH))
    rows = []
    for insert_mean in json.loads(CONTRACT.read_text())["parameters"]["insert_means"]:
        fragments = simulate_pairs(
            sequence,
            coverage=1000,
            error_rate=0.002,
            insert_mean=insert_mean,
            insert_sd=30,
            rng=np.random.default_rng(SEED + insert_mean),
            prefix=f"audit:{insert_mean}",
            source="audit",
        )
        summary = {"requested_insert_mean": insert_mean, **geometry_summary(fragments)}
        summary["mean_within_5bp"] = abs(summary["mean_realized_insert"] - insert_mean) <= 5
        rows.append(summary)
    gates = {
        "all_means_represented": all(row["mean_within_5bp"] for row in rows),
        "overlap_arm_below_300": rows[0]["mean_realized_insert"] < 300 and rows[0]["mean_overlap_bases"] > 0,
        "gapped_arm_above_300": rows[-1]["mean_realized_insert"] > 300 and rows[-1]["mean_unsequenced_gap_bases"] > 0,
    }
    payload = {
        "experiment": "kmer_sphere_v21b_simulator_audit",
        "contract_sha256": sha256(CONTRACT),
        "rows": rows,
        "gates": gates,
        "passed": all(gates.values()),
        "caller_outcomes_generated": False,
    }
    AUDIT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    if not payload["passed"]:
        raise RuntimeError("V21b simulator audit failed")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-contract", action="store_true")
    parser.add_argument("--audit-simulator", action="store_true")
    arguments = parser.parse_args()
    if arguments.prepare_contract == arguments.audit_simulator:
        parser.error("choose exactly one action")
    if arguments.prepare_contract:
        prepare_contract()
    else:
        audit_simulator()


if __name__ == "__main__":
    main()
