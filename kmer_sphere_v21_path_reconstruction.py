"""Freeze and run V21 local sphere-path reconstruction validation."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from Bio import SeqIO


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/10"
PREREG = Path("docs/kmer-sphere-v21-path-reconstruction-preregistration.md")
CONTRACT = Path("results/kmer_sphere_v21_path_reconstruction_contract.json")
V16_CONTRACT = Path("results/kmer_sphere_v16_unselected_genome_contract.json")
V20R_CONTRACT = Path("results/kmer_sphere_v20r_sphere_flow_contract.json")
V19_MANIFEST = Path("release/helixatlas-strain-caller-v1.0.0/release_manifest.json")
SEED = 2026081501
LOCAL_LENGTH = 600
KMER = 21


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
        mapping = str.maketrans("ACGT", "CGTA")
        replacement = local[start:end].translate(mapping)
        metadata = {"start": start, "end": end, "operation": "base_cycle"}
    elif kind == "tandem_repeat_proxy":
        start, end = 275, 325
        motif = local[245:255]
        replacement = motif * 5
        metadata = {"start": start, "end": end, "operation": "five_copy_local_motif", "motif_sha256": text_sha256(motif)}
    elif kind == "hgt_proxy":
        if donor is None:
            raise ValueError("hgt_proxy requires donor sequence")
        start, end = 275, 325
        replacement = donor
        metadata = {"start": start, "end": end, "operation": "frozen_donor_segment", "donor_segment_sha256": text_sha256(donor)}
    else:
        raise ValueError(kind)
    alternate = local[:start] + replacement + local[end:]
    if len(alternate) != len(local) or alternate == local:
        raise RuntimeError("invalid alternate construction")
    return alternate, metadata


def choose_loci(sequence: str, accession: str, donor_sequence: str) -> list[dict]:
    rng = np.random.default_rng(int.from_bytes(hashlib.sha256(f"{SEED}:{accession}".encode()).digest()[:8], "big"))
    kinds = ("substitution", "tandem_repeat_proxy", "hgt_proxy")
    output = []
    candidates = rng.permutation(np.arange(2000, len(sequence) - 2000, 997))
    for position in candidates:
        if len(output) == len(kinds):
            break
        start = int(position) - LOCAL_LENGTH // 2
        local = sequence[start : start + LOCAL_LENGTH]
        if len(local) != LOCAL_LENGTH or set(local) != set(local) & set("ACGT"):
            continue
        entry, exit_node = local[260:280], local[340:360]
        if sequence.count(entry) != 1 or sequence.count(exit_node) != 1:
            continue
        if any(abs(start - row["contig_start"]) < 2000 for row in output):
            continue
        kind = kinds[len(output)]
        donor = donor_sequence[1000 + (int(position) % (len(donor_sequence) - 2050)) :][:50] if kind == "hgt_proxy" else None
        if donor is not None and (len(donor) != 50 or set(donor) - set("ACGT")):
            continue
        alternate, transform = mutate(local, kind, donor)
        output.append(
            {
                "locus_id": f"{accession}_{kind}",
                "context": kind,
                "contig_start": start,
                "local_length": LOCAL_LENGTH,
                "local_sha256": text_sha256(local),
                "alternate_sha256": text_sha256(alternate),
                "entry_node": entry,
                "exit_node": exit_node,
                "transform": transform,
            }
        )
    if len(output) != len(kinds):
        raise RuntimeError(f"could not freeze three loci for {accession}")
    return output


def prepare_contract() -> dict:
    source = json.loads(V16_CONTRACT.read_text())
    panel = source["genome_panel"]
    split_map = {
        row["accession"]: ("development" if index in (0, 2, 4, 6) else "heldout")
        for index, row in enumerate(panel)
    }
    sequences = {row["accession"]: load_longest(Path(row["fasta_path"])) for row in panel}
    frozen = []
    for index, row in enumerate(panel):
        donor_row = panel[(index + 3) % len(panel)]
        loci = choose_loci(sequences[row["accession"]], row["accession"], sequences[donor_row["accession"]])
        for locus in loci:
            if locus["context"] == "hgt_proxy":
                locus["donor_accession"] = donor_row["accession"]
        frozen.append(
            {
                "accession": row["accession"],
                "prior_category": row["category"],
                "split": split_map[row["accession"]],
                "fasta_path": row["fasta_path"],
                "fasta_sha256": row["fasta_sha256"],
                "longest_contig_sha256": text_sha256(sequences[row["accession"]]),
                "loci": loci,
            }
        )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v21_local_path_reconstruction",
        "status": "frozen_before_simulation_development_or_heldout_outcomes",
        "issue": ISSUE,
        "seed": SEED,
        "experimental_unit": "source genome; loci/factor cells/seeds are nested technical observations",
        "panel": frozen,
        "parameters": {
            "kmer": KMER,
            "local_length": LOCAL_LENGTH,
            "read_length": 150,
            "dominant_depth": 10.0,
            "alternate_depths": [0.1, 0.25, 0.5, 1.0],
            "error_rates": [0.002, 0.01],
            "insert_means": [250, 500],
            "insert_sd": 30,
            "sample_types": ["two_strain", "no_target"],
            "technical_seeds": [2026081502, 2026081503],
            "sphere_grid": {
                "beam_width": [16, 32, 64],
                "minimum_fragments": [1, 2],
                "minimum_score_margin": [0.0, 0.10, 0.25],
            },
            "de_novo_grid": {"minimum_edge_count": [2, 3], "beam_width": [32, 64]},
            "maximum_path_edges": 220,
        },
        "gates": {
            "noninferiority_margin": -0.10,
            "minimum_each_genome_exact_at_1x": 0.20,
            "maximum_chimera_rate": 0.02,
            "maximum_no_target_false_alternate_rate": 0.02,
            "minimum_0_1x_correct_or_abstain": 0.80,
            "paired_not_worse_than_broken_link": True,
            "peak_rss_gib_max": 2.0,
            "full_regression": True,
            "v19_v20r_unchanged": True,
        },
        "source_artifacts": {
            str(PREREG): sha256(PREREG),
            str(V16_CONTRACT): sha256(V16_CONTRACT),
            str(V20R_CONTRACT): sha256(V20R_CONTRACT),
            str(V19_MANIFEST): sha256(V19_MANIFEST),
        },
    }
    CONTRACT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    if not args.prepare_contract:
        parser.error("choose --prepare-contract; benchmark commands are added after the contract is frozen")
    payload = prepare_contract()
    print(json.dumps({"contract": str(CONTRACT), "genomes": len(payload["panel"]), "loci": sum(len(row["loci"]) for row in payload["panel"])}, sort_keys=True))


if __name__ == "__main__":
    main()
