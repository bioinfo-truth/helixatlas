"""Private stdin/stdout entry point inside the #141 sandbox."""

import os
import resource
import sys
from time import perf_counter

from scripts.xt2_sample_contract import CASE_SECONDS, INPUT_BYTES, decode_observation, encoded

resource.setrlimit(resource.RLIMIT_CPU, (CASE_SECONDS, CASE_SECONDS))
resource.setrlimit(resource.RLIMIT_FSIZE, (12 * 1024 * 1024, 12 * 1024 * 1024))
os.sched_setaffinity(0, {int(os.environ["XT2_CPU"])})


def no_child_processes(event, _args):
    if event in {"subprocess.Popen", "os.fork", "os.forkpty", "os.exec", "os.posix_spawn", "os.system"}:
        raise RuntimeError("prediction cannot start a subprocess")


started = perf_counter()
# Matplotlib can invoke its system font discovery during dependency import.
# All such imports occur inside the sandbox before an observation is read.
from helixatlas_path.xt2_sample import predict

startup = perf_counter() - started
sys.addaudithook(no_child_processes)
started = perf_counter()
wire = sys.stdin.buffer.read(INPUT_BYTES + 1)
if len(wire) > INPUT_BYTES:
    raise ValueError("oversized sample")
payload = decode_observation(wire)
decode = perf_counter() - started
if sys.argv[2:] not in ([], ["--reuse-open-witness"]):
    raise ValueError("unknown XT2 worker option")
prediction, costs = predict(payload, sys.argv[1], reuse_open_witness=bool(sys.argv[2:]))
usage = resource.getrusage(resource.RUSAGE_SELF)
output = {
    "prediction": prediction,
    "worker_metrics": dict(costs, import_s=startup, read_decode_s=decode, worker_rss_kib=usage.ru_maxrss,
                           user_cpu_s=usage.ru_utime, system_cpu_s=usage.ru_stime),
}
sys.stdout.buffer.write(encoded(output))
