"""JSON entry for high-depth repeat allocations and conditional exact fallback."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

from helixatlas_path.solver import PairObservation
from scripts.fragment_allocation import check_counts, infer_allocations
from scripts.fragment_growth_engine import GrowthConfig
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_pipeline import local_record


def infer_panel(payload):
    seed = PairObservation(**payload["seed"])
    reads = tuple(PairObservation(**row) for row in payload["fragments"])
    config = GrowthConfig(**payload.get("growth", {}))
    allocation = infer_allocations(seed, reads, config)
    output = asdict(allocation) | {"r1_start_ranges": allocation.start_ranges()}
    if allocation.status == "conditional_scope_unresolved" and payload.get("exact_fallback", True):
        exact = infer_occurrences(seed, reads, config)
        output["conditional_exact"] = local_record(exact.inference) | {"owners": exact.owners}
    if "count_queries" in payload:
        output["count_decisions"] = [
            asdict(check_counts(allocation, {int(start): count for start, count in query.items()}))
            for query in payload["count_queries"]
        ]
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(infer_panel(json.loads(args.input.read_text())), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
