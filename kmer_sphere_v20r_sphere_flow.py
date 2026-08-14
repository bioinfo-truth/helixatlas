"""Freeze and audit V20R's lossless oriented sphere-flow representation."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/9"
PREREGISTRATION = Path("docs/kmer-sphere-v20r-sphere-flow-preregistration.md")
CONTRACT = Path("results/kmer_sphere_v20r_sphere_flow_contract.json")
V12A3_PANEL = Path("results/kmer_sphere_v12a3_panel.json")
V12A3_IDENTITY = Path("results/kmer_sphere_v12a3_identity.json")
V19_MANIFEST = Path("release/helixatlas-strain-caller-v1.0.0/release_manifest.json")

REAL_BLOCKS = (
    ("SRR9729124", "strain_alias", 400_000),
    ("SRR9729120", "strain_alias", 400_000),
    ("SRR22121293", "exact_biosample_outside_both", 400_000),
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def prepare_contract() -> dict:
    panel = json.loads(V12A3_PANEL.read_text())
    panel_runs = {row["run_accession"]: row for row in panel["runs"]}
    blocks = []
    for accession, provenance, prefix_pairs in REAL_BLOCKS:
        row = panel_runs[accession]
        if row["provenance"] != provenance:
            raise RuntimeError(f"V12a3 provenance drift for {accession}")
        blocks.append(
            {
                "run_accession": accession,
                "provenance": provenance,
                "selection": {"method": "prefix", "pairs": prefix_pairs},
                "source_total_pairs": row["ena_read_count"],
                "files": [
                    {
                        "path": f"data/v12a3/reads/{source['name']}",
                        "bytes": source["size"],
                        "md5": source["md5"],
                    }
                    for source in row["files"]
                ],
            }
        )
    payload = {
        "schema_version": 1,
        "experiment": "kmer_sphere_v20r_lossless_oriented_sphere_flow",
        "status": "frozen_before_implementation_benchmark_and_real_read_outcomes",
        "issue": ISSUE,
        "preregistration": str(PREREGISTRATION),
        "representation": {
            "baseline_k": 31,
            "allowed_k": {"minimum": 1, "maximum": 31},
            "alphabet_code": {"A": 0, "C": 1, "G": 2, "T": 3},
            "node": "oriented unsigned two-bit k-mer code",
            "edge": "oriented unsigned two-bit (k+1)-mer code",
            "reverse_complement_canonicalization": False,
            "universal_graph_materialized": False,
            "ambiguity_policy": "exact exception retained; graph walk split",
            "canonical_observation": "ordered lossless paired record",
            "derived_indexes": ["oriented_node_flow", "directed_edge_flow", "ordered_pair_links"],
        },
        "random_seeds": [2026081401, 2026081402, 2026081403, 2026081404],
        "real_read_blocks": blocks,
        "real_pair_total": sum(row[2] for row in REAL_BLOCKS),
        "gates": {
            "real_pairs_exact": 1_200_000,
            "semantic_roundtrip_exact": True,
            "fixture_byte_determinism": True,
            "batch_invariant_flow": True,
            "direct_oracles_exact": True,
            "invalid_inputs_fail_closed": True,
            "peak_rss_gib_max": 4.0,
            "encode_pairs_per_second_min": 1500.0,
            "decode_pairs_per_second_min": 4000.0,
            "flow_pairs_per_second_min": 1000.0,
            "store_to_decoded_gzip_ratio_max": 4.0,
            "v19_release_unchanged": True,
            "full_regression_pass": True,
        },
        "claim_boundary": {
            "supported": "representation fidelity and bounded engineering cost",
            "excluded": [
                "strain detection",
                "abundance estimation",
                "assembly accuracy",
                "error correction",
                "superiority to published tools",
            ],
        },
        "source_artifacts": {
            str(PREREGISTRATION): sha256(PREREGISTRATION),
            str(V12A3_PANEL): sha256(V12A3_PANEL),
            str(V12A3_IDENTITY): sha256(V12A3_IDENTITY),
            str(V19_MANIFEST): sha256(V19_MANIFEST),
        },
    }
    write_json(CONTRACT, payload)
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare-contract", action="store_true")
    args = parser.parse_args()
    if not args.prepare_contract:
        parser.error("choose --prepare-contract (audit command is added after implementation)")
    payload = prepare_contract()
    print(json.dumps({"contract": str(CONTRACT), "status": payload["status"]}, sort_keys=True))


if __name__ == "__main__":
    main()
