"""Read-only inventory of public anonymous PE150 structure for Issue #147."""

from collections import Counter
from io import BytesIO
from itertools import combinations
import json
from pathlib import Path
import subprocess
import tarfile
from tempfile import TemporaryDirectory

from helixatlas_path.xt2_m1_prototype import PrototypeConfig, SegmentGraph, verify_inputs, verify_placements
from scripts.xt2_sample_contract import GAP, LEFT, RIGHT, decode_observation, digest, encoded
from scripts.xt2_sample_reference import aligned_track, open_components, placement_scan, raw_records


ARCHIVE = ("92678975214b77ae4179405c71176ccb899b7137:"
           "benchmarks/xt2-m1b-140/oracle-recheck/packages.tar.gz")
ARCHIVE_SHA256 = "da7d1a7ef7e31a63ff5ea604f7a77692cf665aa3f5cccc68e82804a55812d117"
PANEL = Path("benchmarks/xt2-sample-v1")
PANEL_MANIFEST_SHA256 = "2ba43559d7fa09f4022ead41182884ff2273dbae31b63a323209c811005a702a"
CASE_NAMES = ("baseline",) + tuple(
    f"{family}-{size}" for family in ("parallel", "short_series", "long_corridor")
    for size in ("1-600", "2-600", "2-1200")
)


def short_series_witnesses(graph, domains, fragments, covers):
    """Find example molecules with one discriminating arm observed by each mate."""
    first, second = covers[0]
    witnesses = {}
    for path, other in ((first, second), (second, first)):
        arms = [graph.segments[part].sequence for part in graph.paths[path] if part not in graph.paths[other]]
        opposing = [graph.segments[part].sequence for part in graph.paths[other] if part not in graph.paths[path]]
        if len(arms) != 2 or len(opposing) != 2:
            raise ValueError("expected two opposing arms in the short-series case")
        seen = set()
        witnesses[path] = []
        for fragment in sorted(fragments, key=lambda row: row.fragment_id):
            domain = domains[fragment.fragment_id]
            if set(domain) != {path} or len(domain[path]) != 1:
                continue
            (placement,) = domain[path]
            if placement[:2] in seen:
                continue
            for read, arm, alternative in zip(fragment.oriented(), arms, opposing, strict=True):
                if not any(word in arm and word not in alternative for word in
                           (read[i:i + graph.k] for i in range(len(read) - graph.k + 1))):
                    break
            else:
                witnesses[path].append({"fragment": fragment.fragment_id, "placement": placement})
                seen.add(placement[:2])
                if len(seen) == 2:
                    break
        if len(seen) != 2:
            raise ValueError("need two distinct paired starts spanning the two arms")
    return witnesses


def public_case(archive, name, directory, config):
    """Read only the allowlisted FASTQ pair and its checksum manifest."""
    for relative in ("SHA256SUMS", "synthetic/input/R1.fastq", "synthetic/input/R2.fastq"):
        target = directory / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        with archive.extractfile(f"packages/{name}/{relative}") as source:
            target.write_bytes(source.read())
    return verify_inputs(directory, config)


def older_case(archive, name, directory):
    config = PrototypeConfig()
    inputs = public_case(archive, name, directory, config)
    graph = SegmentGraph.build(inputs.fragments, config)
    domains, open_seeds = {}, set()
    for fragment in sorted(inputs.fragments, key=lambda row: row.fragment_id):
        local = graph.neighbourhood(fragment, config.extension_segments)
        if any(neighbor not in local for part in local for neighbor in
               graph.successors[part] + graph.predecessors[part]):
            open_seeds.add(fragment.fragment_id)
        domains[fragment.fragment_id] = {
            path: placements for path, sequence in graph.path_sequences.items()
            if (placements := verify_placements(sequence, fragment, (0, len(sequence)), config))
        }
    if any(not domain for domain in domains.values()):
        raise ValueError(f"{name}: observed fragment lacks a placement")
    signatures = {frozenset(domain) for domain in domains.values()}
    for count in range(1, len(graph.paths) + 1):
        covers = [paths for paths in combinations(sorted(graph.paths), count)
                  if all(not domain.isdisjoint(paths) for domain in signatures)]
        if covers:
            break
    cover_paths = set().union(*covers)
    narrowed = [key for key, domain in domains.items()
                if len(domain) > 1 and len(cover_paths.intersection(domain)) == 1]
    shortlist = [key for key in narrowed if key not in open_seeds
                 and len(domains[key]) == 2 and all(len(rows) == 1 for rows in domains[key].values())]
    counts = Counter((key in open_seeds, len(domain)) for key, domain in domains.items())
    result = {
        "case": name, "inputs": {path: info["sha256"] for path, info in inputs.files["files"].items()},
        "fragments": len(domains), "paths": {path: len(seq) for path, seq in graph.path_sequences.items()},
        "placement_domain_counts": [
            {"window_open": boundary, "paths": paths, "fragments": count}
            for (boundary, paths), count in sorted(counts.items())
        ],
        "minimum_covers": covers, "multicandidate_narrowed_in_minimum_covers": len(narrowed),
        "closed_two_placement_shortlist": len(shortlist),
        "first_seed": ({"fragment": shortlist[0], "placements": domains[shortlist[0]]}
                       if shortlist else None),
    }
    if name == "short_series-1-600":
        if len(covers) != 1 or len(covers[0]) != 2 or not shortlist:
            raise ValueError("expected a closed seed window and one minimum two-path cover")
        seed = next(row for row in inputs.fragments if row.fragment_id == shortlist[0])
        result["seed_anchors"] = graph.anchors[seed.fragment_id]
        result["seed_window"] = sorted(graph.neighbourhood(seed, config.extension_segments))
        result["bridge_witnesses"] = short_series_witnesses(graph, domains, inputs.fragments, covers)
        result["graph_segments"] = {
            part.identifier: {"length": part.length, "successors": graph.successors[part.identifier]}
            for part in graph.segments
        }
    return result


def sample_case(index, entry):
    data = (PANEL / "input" / (entry["id"] + ".json")).read_bytes()
    if digest(data) != entry["sha256"]:
        raise ValueError(f"#141 sample {index} input SHA-256 mismatch")
    payload = decode_observation(data)
    records = raw_records(payload)
    spans = {span for _, span, _, _ in records}
    observation = sorted((r["r1"], r["r2"], r["q1"], r["q2"]) for r in payload["fragments"])
    result = {
        "sample": index, "input_sha256": digest(data), "observation_bag_sha256": digest(encoded(observation)),
        "fragments": len(records), "skeletons": len(spans),
    }
    if all(span.count(LEFT) == span.count(RIGHT) == 1 and
           span.index(LEFT) + len(LEFT) <= span.index(RIGHT) for span in spans):
        result["distinct_paired_cores"] = len({
            span[span.index(LEFT):span.index(RIGHT) + len(RIGHT)] for span in spans
        })
    elif all(LEFT not in span and RIGHT not in span for span in spans):
        groups = sorted(open_components(spans))
        tracks = [aligned_track(group) for group in groups]
        if len(tracks) != 2 or any(track is None for track in tracks):
            raise ValueError(f"#141 sample {index}: expected two aligned tracks")
        left, right = tracks
        seed = min(row for row in records if row[1] == groups[0][0])
        result.update({
            "skeletons_per_island": list(map(len, groups)), "island_lengths": list(map(len, tracks)),
            "seed_fragment": seed[0], "seed_span_sha256": digest(seed[1].encode()),
            "island_seed_placements": [list(placement_scan(track, *seed[2:])) for track in tracks],
            "repeat_witness_seed_placements": list(placement_scan(("N" * GAP).join((left, right, left)), *seed[2:])),
        })
    else:
        raise ValueError(f"#141 sample {index}: unexpected partial markers")
    return result


def main():
    manifest = (PANEL / "manifest.json").read_bytes()
    if digest(manifest) != PANEL_MANIFEST_SHA256:
        raise ValueError("#141 manifest SHA-256 mismatch")
    sample_cases = [sample_case(index, entry) for index, entry in enumerate(json.loads(manifest)["samples"])]
    archive_bytes = subprocess.check_output(["git", "show", ARCHIVE])
    if digest(archive_bytes) != ARCHIVE_SHA256:
        raise ValueError("#140 public FASTQ archive SHA-256 mismatch")
    with tarfile.open(fileobj=BytesIO(archive_bytes), mode="r:gz") as archive, TemporaryDirectory() as temp:
        older_cases = [older_case(archive, name, Path(temp) / name) for name in CASE_NAMES]
    print(json.dumps({"issue_140": older_cases, "issue_141": sample_cases}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
