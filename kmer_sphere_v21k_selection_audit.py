"""Audit the V21k candidates against the frozen pre-qualification history."""

from __future__ import annotations

import gzip
import json
import re
import subprocess
from pathlib import Path

import pyfastani
from Bio import SeqIO


HISTORY_COMMIT = "5eebfabcd8cfa8dd41e66d06f5a9f3ec82599c5d"
DATA_ROOT = Path("data/ncbi/v21k_qualification")
RESULT = Path("results/kmer_sphere_v21k_selection_audit.json")
CLUSTER_ANI = 95.0
CANDIDATES = (
    "GCF_000005845.2",
    "GCF_000006765.1",
    "GCF_000006945.2",
    "GCF_000009045.1",
    "GCF_000013425.1",
    "GCF_000240185.1",
)


def _contigs(path: Path) -> list[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return [str(record.seq).upper() for record in SeqIO.parse(handle, "fasta")]


def _historical_accessions() -> list[str]:
    result = subprocess.run(
        [
            "git",
            "grep",
            "-h",
            "-o",
            "-E",
            r"GCF_[0-9]+\.[0-9]+",
            HISTORY_COMMIT,
            "--",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    return sorted(set(result.stdout.split()))


def _fasta_paths(accessions: set[str], root: Path) -> dict[str, Path]:
    output: dict[str, Path] = {}
    for path in sorted(root.rglob("*")):
        if not path.name.endswith((".fna", ".fna.gz")):
            continue
        match = re.search(r"GCF_\d+\.\d+", str(path))
        if match and match.group() in accessions:
            output.setdefault(match.group(), path)
    return output


def run() -> dict:
    historical = _historical_accessions()
    overlap = sorted(set(historical) & set(CANDIDATES))
    historical_paths = _fasta_paths(set(historical), Path("data"))
    candidate_paths = _fasta_paths(set(CANDIDATES), DATA_ROOT)
    if len(historical_paths) != len(historical):
        missing = sorted(set(historical) - historical_paths.keys())
        raise RuntimeError(f"historical FASTAs missing: {missing}")
    if set(candidate_paths) != set(CANDIDATES):
        raise RuntimeError("candidate FASTA set is incomplete")

    historical_sketch = pyfastani.Sketch()
    parameters = {
        "k": historical_sketch.k,
        "window_size": historical_sketch.window_size,
        "fragment_length": historical_sketch.fragment_length,
        "percentage_identity_reporting_floor": (
            historical_sketch.percentage_identity
        ),
        "minimum_fraction": historical_sketch.minimum_fraction,
    }
    for accession, path in sorted(historical_paths.items()):
        historical_sketch.add_draft(accession, _contigs(path))
    historical_mapper = historical_sketch.index()
    history_hits = []
    candidate_contigs = {
        accession: _contigs(path) for accession, path in candidate_paths.items()
    }
    for accession, contigs in sorted(candidate_contigs.items()):
        for hit in historical_mapper.query_draft(contigs, threads=4):
            history_hits.append(
                {
                    "candidate": accession,
                    "historical": hit.name,
                    "ani": hit.identity,
                    "matching_fragments": hit.matches,
                    "query_fragments": hit.fragments,
                }
            )

    candidate_sketch = pyfastani.Sketch()
    for accession, contigs in sorted(candidate_contigs.items()):
        candidate_sketch.add_draft(accession, contigs)
    candidate_mapper = candidate_sketch.index()
    pairwise = []
    for accession, contigs in sorted(candidate_contigs.items()):
        for hit in candidate_mapper.query_draft(contigs, threads=4):
            if hit.name == accession:
                continue
            pairwise.append(
                {
                    "query": accession,
                    "reference": hit.name,
                    "ani": hit.identity,
                    "matching_fragments": hit.matches,
                    "query_fragments": hit.fragments,
                }
            )
    maximum_pairwise = max((row["ani"] for row in pairwise), default=0.0)
    payload = {
        "schema_version": 1,
        "experiment": "v21k_ani_cluster_selection_audit",
        "status": "completed_before_qualification_outcomes",
        "history_commit": HISTORY_COMMIT,
        "historical_accession_count": len(historical),
        "historical_accessions": historical,
        "candidate_accessions": list(CANDIDATES),
        "exact_accession_overlap": overlap,
        "historical_fasta_count": len(historical_paths),
        "candidate_fasta_count": len(candidate_paths),
        "ani_cluster_threshold": CLUSTER_ANI,
        "pyfastani_version": pyfastani.__version__,
        "pyfastani_parameters": parameters,
        "candidate_to_history_reported_hits": sorted(
            history_hits, key=lambda row: (row["candidate"], row["historical"])
        ),
        "candidate_pairwise_reported_hits": sorted(
            pairwise, key=lambda row: (row["query"], row["reference"])
        ),
        "maximum_nonself_candidate_pair_ani": maximum_pairwise,
        "checks": {
            "zero_exact_accession_overlap": not overlap,
            "all_historical_fastas_audited": len(historical_paths)
            == len(historical),
            "all_candidate_fastas_audited": len(candidate_paths)
            == len(CANDIDATES),
            "candidate_history_cluster_disjoint": not history_hits,
            "candidate_pair_cluster_disjoint": maximum_pairwise < CLUSTER_ANI,
        },
    }
    payload["passed"] = all(payload["checks"].values())
    return payload


if __name__ == "__main__":
    result = run()
    RESULT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))
