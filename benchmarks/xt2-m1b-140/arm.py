"""Timed single-process arm for the frozen #137 prototype."""
import json
import os
from pathlib import Path
import resource
import sys
from time import perf_counter


def main():
    start = perf_counter()
    def audit(event, args):
        if event == "subprocess.Popen" and args[0] == "fc-list":
            # Matplotlib falls back to bundled fonts. Rendering is outside this evaluation.
            raise FileNotFoundError("System font probing is disabled for metering")
        if event in {"subprocess.Popen", "os.fork", "os.posix_spawn", "os.exec", "os.system"}:
            raise RuntimeError(f"Unexpected child process: {event}")

    sys.addaudithook(audit)
    resource.setrlimit(resource.RLIMIT_AS, (2**31, 2**31))
    import helixatlas_path.xt2_m1_prototype as prototype

    view = sys.argv[1]
    config = prototype.PrototypeConfig()
    costs = {}

    def meter(owner, name, category):
        operation = getattr(owner, name)

        def measured(*args, **kwargs):
            started = perf_counter()
            try:
                return operation(*args, **kwargs)
            finally:
                costs[category] = costs.get(category, 0.0) + perf_counter() - started

        setattr(owner, name, measured)

    meter(prototype.LocalSegmentBackend, "build", "index")
    if view == "D":
        meter(prototype.PointCloud, "__init__", "embedding")
        meter(prototype.PointCloud, "paired_trend", "shape")
        meter(prototype.PointCloud, "port_centroids", "shape")
        meter(prototype, "_morphology_ranking", "shape")
    meter(prototype, "verify_candidate_request", "verify")

    t = perf_counter()
    case = prototype.verify_inputs(Path("/input"), config)
    load = perf_counter() - t
    t = perf_counter()
    records = prototype.search_independently(
        case.fragments, view, config, prototype.REPLAY_SEED, prototype.ReplayLimits()
    )
    search = perf_counter() - t
    t = perf_counter()
    with Path("/output/predictions.json").open("x") as stream:
        json.dump(records, stream, separators=(",", ":"))
        stream.flush()
        os.fsync(stream.fileno())
    landing = perf_counter() - t
    peak_kib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps({
        "in_process_s": perf_counter() - start, "load_s": load, "index_s": costs["index"],
        "search_total_s": search, "search_other_s": search - sum(costs.values()),
        "verify_s": costs.get("verify", 0), "embedding_s": costs.get("embedding", 0),
        "shape_s": costs.get("shape", 0), "output_s": landing, "tree_peak_kib": peak_kib,
        "threads": len(os.listdir("/proc/self/task")), "affinity": sorted(os.sched_getaffinity(0)),
    }))


if __name__ == "__main__":
    main()
