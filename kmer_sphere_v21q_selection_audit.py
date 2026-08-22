"""Audit V21q candidates against all history before caller outcomes exist."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import subprocess
from pathlib import Path

import pyfastani
from Bio import SeqIO


ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/117"
HISTORY_COMMIT = "fe1fae99de182dbc6c854c84699b2f1ac9d297f3"
DATA_ROOT = Path("data/ncbi/v21q_candidates")
METADATA = Path("data/ncbi/v21q_candidates_metadata.tsv")
RESULT = Path("results/kmer_sphere_v21q_selection_audit.json")
CLUSTER_ANI = 95.0
CANDIDATES = (
    "GCF_000195955.2",
    "GCF_000006745.1",
    "GCF_000008805.1",
    "GCF_000196035.1",
    "GCF_000009085.1",
    "GCF_001077675.1",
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


def _metadata_rows() -> dict[str, dict[str, str]]:
    with METADATA.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {
        row["assembly_accession"]: row
        for row in rows
        if row["local_filename"].endswith("_genomic.fna.gz")
    }


def _download_md5(path: Path) -> tuple[str, str]:
    expected = None
    for line in (path.parent / "MD5SUMS").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if Path(name).name == path.name:
            expected = digest
            break
    if expected is None:
        raise RuntimeError(f"download checksum missing for {path}")
    observed = hashlib.md5(path.read_bytes(), usedforsecurity=False).hexdigest()
    return expected, observed


def run() -> dict:
    historical = _historical_accessions()
    historical_paths = _fasta_paths(set(historical), Path("data"))
    candidate_paths = _fasta_paths(set(CANDIDATES), DATA_ROOT)
    metadata = _metadata_rows()
    if set(candidate_paths) != set(CANDIDATES):
        raise RuntimeError("candidate FASTA set is incomplete")

    candidate_contigs = {
        accession: _contigs(path) for accession, path in candidate_paths.items()
    }
    historical_sketch = pyfastani.Sketch()
    for accession, path in sorted(historical_paths.items()):
        historical_sketch.add_draft(accession, _contigs(path))
    historical_mapper = historical_sketch.index()
    history_hits = []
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
    pairwise_hits = []
    for accession, contigs in sorted(candidate_contigs.items()):
        for hit in candidate_mapper.query_draft(contigs, threads=4):
            if hit.name == accession:
                continue
            pairwise_hits.append(
                {
                    "query": accession,
                    "reference": hit.name,
                    "ani": hit.identity,
                    "matching_fragments": hit.matches,
                    "query_fragments": hit.fragments,
                }
            )

    candidate_rows = []
    for accession in CANDIDATES:
        path = candidate_paths[accession]
        row = metadata[accession]
        contigs = candidate_contigs[accession]
        expected_md5, observed_md5 = _download_md5(path)
        assembly_report = next(path.parent.glob("*_assembly_report.txt"))
        report_text = assembly_report.read_text()
        candidate_rows.append(
            {
                "accession": accession,
                "organism": row["organism_name"],
                "species_taxid": int(row["species_taxid"]),
                "biosample": row["biosample"],
                "assembly_level": row["assembly_level"],
                "version_status": row["version_status"],
                "refseq_category": row["refseq_category"],
                "fasta_path": str(path),
                "assembly_report_path": str(assembly_report),
                "fasta_md5_expected": expected_md5,
                "fasta_md5_observed": observed_md5,
                "download_md5_matches": expected_md5 == observed_md5,
                "contig_count": len(contigs),
                "total_bases": sum(map(len, contigs)),
                "longest_contig_bases": max(map(len, contigs)),
                "non_acgt_bases": sum(
                    sum(base not in "ACGT" for base in contig) for contig in contigs
                ),
                "report_complete_genome": "# Assembly level: Complete Genome"
                in report_text,
            }
        )

    maximum_history_ani = max((row["ani"] for row in history_hits), default=0.0)
    maximum_pairwise_ani = max(
        (row["ani"] for row in pairwise_hits), default=0.0
    )
    exact_overlap = sorted(set(historical) & set(CANDIDATES))
    checks = {
        "zero_exact_accession_overlap": not exact_overlap,
        "all_historical_fastas_audited": len(historical_paths) == len(historical),
        "all_candidate_fastas_audited": len(candidate_paths) == len(CANDIDATES),
        "all_candidate_metadata_present": set(metadata) >= set(CANDIDATES),
        "all_candidates_complete": all(
            row["assembly_level"] == "Complete Genome"
            and row["report_complete_genome"]
            for row in candidate_rows
        ),
        "all_candidates_latest": all(
            row["version_status"] == "latest" for row in candidate_rows
        ),
        "all_download_checksums_match": all(
            row["download_md5_matches"] for row in candidate_rows
        ),
        "all_candidates_have_long_complete_sequence": all(
            row["longest_contig_bases"] >= 1_000_000 for row in candidate_rows
        ),
        "candidate_history_cluster_disjoint": maximum_history_ani < CLUSTER_ANI,
        "candidate_pair_cluster_disjoint": maximum_pairwise_ani < CLUSTER_ANI,
    }
    payload = {
        "schema_version": 1,
        "experiment": "v21q_genome_disjoint_selection_audit",
        "issue": ISSUE,
        "status": "completed_before_caller_outcomes",
        "history_commit": HISTORY_COMMIT,
        "ani_cluster_threshold": CLUSTER_ANI,
        "historical_accession_count": len(historical),
        "historical_accessions": historical,
        "historical_fasta_count": len(historical_paths),
        "candidate_accessions": list(CANDIDATES),
        "candidate_fasta_count": len(candidate_paths),
        "exact_accession_overlap": exact_overlap,
        "candidate_rows": candidate_rows,
        "pyfastani_version": pyfastani.__version__,
        "pyfastani_parameters": {
            "k": historical_sketch.k,
            "window_size": historical_sketch.window_size,
            "fragment_length": historical_sketch.fragment_length,
            "percentage_identity_reporting_floor": historical_sketch.percentage_identity,
            "minimum_fraction": historical_sketch.minimum_fraction,
        },
        "candidate_to_history_reported_hits": sorted(
            history_hits, key=lambda row: (row["candidate"], row["historical"])
        ),
        "candidate_pairwise_reported_hits": sorted(
            pairwise_hits, key=lambda row: (row["query"], row["reference"])
        ),
        "maximum_candidate_to_history_ani": maximum_history_ani,
        "maximum_nonself_candidate_pair_ani": maximum_pairwise_ani,
        "checks": checks,
        "passed": all(checks.values()),
    }
    return payload


if __name__ == "__main__":
    result = run()
    RESULT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))
