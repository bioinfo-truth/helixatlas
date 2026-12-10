"""Replay the fixed #151 point map from anonymous prediction inputs only."""

from __future__ import annotations

import argparse
from collections import defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from helixatlas_sphere.fastq import iter_pairs
from pilot import splitmix64
from vectorizers import oriented_kmer_codes


MAP = {
    "source_commit": "60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5",
    "source_entry": "helixatlas_path/xt2_m1_prototype.py:_sketch,PointCloud.__init__",
    "version": "xt2-single-read-map-v1",
    "embedding_kmer": 15,
    "embedding_dim": 8192,
    "projection_seed": 20261209,
    "coordinate_decimal_places": 12,
}
INPUT_NAMES = ("R1.fastq", "R2.fastq", "queries.json")


def file_hash(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def json_bytes(value: object) -> bytes:
    return (json.dumps(value, sort_keys=True, indent=2) + "\n").encode("ascii")


def project_reads(reads: dict[str, tuple[str, str]]) -> dict[tuple[str, int], list[float]]:
    """Extract the sketch and point operations from the fixed #137 source."""
    dim = MAP["embedding_dim"]
    generator = np.random.default_rng(MAP["projection_seed"])
    projection = generator.standard_normal((dim, 2)) / math.sqrt(dim)
    points = {}
    for fragment, pair in reads.items():
        for mate, read in enumerate(pair, start=1):
            counts: dict[int, float] = defaultdict(float)
            for forward, reverse in oriented_kmer_codes(read, MAP["embedding_kmer"]):
                hashed = splitmix64(min(forward, reverse))
                counts[hashed % dim] += 1.0 if (hashed >> 63) == 0 else -1.0
            vector = np.zeros(dim, dtype=np.float64)
            for column, value in counts.items():
                vector[column] = value
            norm = float(np.linalg.norm(vector))
            if norm == 0.0:
                raise ValueError("empty read sketch")
            point = (vector / norm) @ projection
            points[fragment, mate] = [round(float(x), MAP["coordinate_decimal_places"]) for x in point]
    return points


def load_inputs(root: Path) -> tuple[dict, dict[str, tuple[str, str]]]:
    query = json.loads((root / "queries.json").read_bytes())
    if query["schema"] != "xt2-sphere-151-queries-v1":
        raise ValueError("incorrect query schema")
    reads = {}
    for _, fragment, r1, r2 in iter_pairs(root / "R1.fastq", root / "R2.fastq"):
        if fragment in reads or (r1.header, r2.header) != (f"@{fragment}/1", f"@{fragment}/2"):
            raise ValueError(f"duplicate or invalid paired identifier: {fragment}")
        if any(len(record.sequence) != 150 or set(record.sequence) - set("ACGT")
               or record.quality != "I" * 150 for record in (r1, r2)):
            raise ValueError(f"invalid synthetic PE150 record: {fragment}")
        reads[fragment] = (r1.sequence, r2.sequence)
    members = [fragment for case in query["cases"] for fragment in case["fragments"]]
    if sorted(members) != sorted(reads):
        raise ValueError("each paired record must occur in exactly one case")
    for name in ("case_id", "pair_id"):
        if len({case[name] for case in query["cases"]}) != len(query["cases"]):
            raise ValueError(f"duplicate {name}")
    return query, reads


def replay(root: Path) -> dict:
    query, reads = load_inputs(root)
    points = project_reads(reads)
    files = {name: file_hash(root / name) for name in INPUT_NAMES}
    constraints = query["constraints"]
    case_outputs = []
    for case in query["cases"]:
        cloud = {(fragment, mate): points[fragment, mate]
                 for fragment in case["fragments"] for mate in (1, 2)}
        ends = []
        for end in (case["source"], case["target"]):
            fragment, mate, offset = end["fragment"], end["mate"], end["raw_offset"]
            if mate != 1 or not 0 <= offset <= 150 - constraints["anchor_k"]:
                raise ValueError(f"invalid forward anchor: {end}")
            ends.append({**end, "direction": "+", "xy": cloud[fragment, mate]})
        source, target = ends
        origin = (source["fragment"], source["mate"])
        dest = (target["fragment"], target["mate"])
        if source["fragment"] != case["seed_fragment"] or dest == origin:
            raise ValueError("query must start on its seed and end at another point")
        distances = {key: math.dist(cloud[origin], xy) for key, xy in cloud.items() if key != origin}
        distance = distances[dest]
        rank = 1 + sum(value < distance for value in distances.values())
        case_outputs.append({
            "case_id": case["case_id"],
            "seed_fragment": case["seed_fragment"],
            "window_length": case["window_length"],
            "points": [{"fragment": key[0], "mate": key[1], "xy": xy} for key, xy in cloud.items()],
            "pair": {"id": case["pair_id"], "source": source, "target": target,
                     "euclidean_distance_from_serialized_xy": distance,
                     "strict_neighbour_rank": rank, "other_points": len(distances)},
        })
    return {
        "schema": "xt2-sphere-151-candidates-v1",
        "input_files_sha256": files,
        "input_sha256": sha256(json_bytes(files)).hexdigest(),
        "denominator": {"cases": len(case_outputs), "directed_pairs": len(case_outputs),
                        "fragments": len(reads), "reads": 2 * len(reads)},
        "constraints": constraints,
        "map": MAP,
        "cases": case_outputs,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prediction", type=Path)
    parser.add_argument("--check", action="store_true", help="compare to prediction/candidates.json")
    args = parser.parse_args()
    result = json_bytes(replay(args.prediction))
    if args.check:
        frozen = args.prediction / "candidates.json"
        if frozen.read_bytes() != result:
            raise SystemExit(f"mapping replay differs: {frozen}")
        print(f"OK {frozen} sha256={sha256(result).hexdigest()}")
    else:
        print(result.decode("ascii"), end="")


if __name__ == "__main__":
    main()
