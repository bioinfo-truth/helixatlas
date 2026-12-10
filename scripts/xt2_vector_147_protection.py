"""Recheck #137's known pair00000 counterexample through its legacy replay."""

from io import BytesIO
import json
from pathlib import Path
import subprocess
import tarfile
from tempfile import TemporaryDirectory

from helixatlas_path.xt2_m1_prototype import (
    PointCloud, PrototypeConfig, build_base_replay, fragment_from_replay_target,
    morphology_input_controls_from_replay, port_centroids_from_replay, prediction_from_replay,
    replay_projection, verify_replay,
)
from scripts.xt2_sample_contract import digest
from scripts.xt2_vector_147_inventory import ARCHIVE, ARCHIVE_SHA256, public_case


def main():
    data = subprocess.check_output(["git", "show", ARCHIVE])
    if digest(data) != ARCHIVE_SHA256:
        raise ValueError("#140 public archive SHA-256 mismatch")
    config = PrototypeConfig()
    with tarfile.open(fileobj=BytesIO(data), mode="r:gz") as archive, TemporaryDirectory() as temp:
        case = public_case(archive, "baseline", Path(temp), config)
        replay = build_base_replay(case, config)
    verify_replay(replay)
    targets = replay_projection(replay, "D")["targets"]
    cloud = PointCloud(tuple(map(fragment_from_replay_target, targets)), config)
    centroids = port_centroids_from_replay(targets, cloud)
    target = next(row for row in targets if row["target_id"] == "pair00000")
    base = prediction_from_replay(target, "C", config)
    guard = morphology_input_controls_from_replay([target], cloud, centroids, config)["negative"]
    expected = {"P1.9.5": ((2930, 3130, 350),), "P2.9.5": ((2974, 3174, 350),)}
    if base.status != "set_asserted" or base.placements != expected or not guard:
        raise ValueError("pair00000 did not retain the two fixed placements and a preference flip")
    if not all(guard[key] for key in (
        "c_prediction_unchanged", "d_status_unchanged", "d_class_unchanged", "d_placements_unchanged",
    )):
        raise ValueError("pair00000 lost a verified alternative during the legacy preference flip")
    print(json.dumps({
        "entry": "morphology_input_controls_from_replay",
        "fragment": base.fragment_id,
        "complete": target["response"]["complete"],
        "status": base.status,
        "placements": base.placements,
        "guard": guard,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
