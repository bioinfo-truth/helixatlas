"""Reproducible whole-library prefix normalization and paired adapter trimming."""
from contextlib import contextmanager
from hashlib import sha256
import fcntl
import json
import os
from pathlib import Path
import platform
import subprocess
from tempfile import mkdtemp
from time import monotonic

from scripts.fragment_adapter_qc import MINIMUM_OVERLAP, TRUSEQ


def digest(path):
    h = sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def describe(path):
    path = Path(path).resolve()
    return dict(path=str(path), bytes=path.stat().st_size, sha256=digest(path))


@contextmanager
def locked(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def timed_run(args, log):
    """Measure process time and maximum individual process RSS (including children)."""
    log = Path(log)
    times = log.with_suffix(".time")
    darwin = platform.system() == "Darwin"
    flags = ["-lp"] if darwin else ["-v"]
    start = monotonic()
    with log.open("wb") as out, times.open("wb") as err:
        subprocess.run(["/usr/bin/time", *flags, *map(str, args)], stdout=out, stderr=err, check=True)
    lines = times.read_text().splitlines()
    if darwin:
        rss = next(int(line.split()[0]) for line in lines if "maximum resident set size" in line)
    else:
        rss = next(int(line.split(":")[1]) * 1024 for line in lines if "Maximum resident set size" in line)
    return dict(wall_seconds=monotonic() - start, peak_rss_bytes=rss,
                rss_definition="maximum individual process RSS reported by system time")


def adapter_settings(version):
    return dict(cutadapt_version=version, length=150, min_overlap=MINIMUM_OVERLAP,
                adapters=list(TRUSEQ), error_rate=0.10, allow_indels=False)


def cutadapt_version(cutadapt):
    return subprocess.check_output([str(cutadapt), "--version"], text=True).strip()


def prepare_qc(r1, r2, directory, *, cutadapt):
    directory = Path(directory)
    inputs = [describe(p) for p in (r1, r2)]
    cutadapt = str(Path(cutadapt).resolve()) if "/" in str(cutadapt) else str(cutadapt)
    settings = dict(inputs=inputs, **adapter_settings(cutadapt_version(cutadapt)))
    with locked(directory.parent / (directory.name + ".lock")):
        if directory.exists():
            saved = json.loads((directory/"qc.json").read_text())
            if saved["settings"] != settings:
                raise ValueError("QC checkpoint belongs to different raw input or settings")
            for i, expected in enumerate(saved["trimmed"], 1):
                if describe(directory / f"trimmed-{i}.fastq")["sha256"] != expected["sha256"]:
                    raise ValueError("QC checkpoint changed")
            return saved
        work = Path(mkdtemp(prefix=f".{directory.name}-", dir=directory.parent))
        prefix = [work/f"prefix-{i}.fastq" for i in (1, 2)]
        trimmed = [work/f"trimmed-{i}.fastq" for i in (1, 2)]
        stages = {}
        stages["prefix"] = timed_run([cutadapt, "-j", "4", "-l", "150", "-L", "150",
                                     "-o", prefix[0], "-p", prefix[1], "--json", work/"prefix.json",
                                     *(x["path"] for x in inputs)], work/"prefix.log")
        stages["adapter"] = timed_run([cutadapt, "-j", "4", "--no-indels", "-O", str(MINIMUM_OVERLAP), "-e", "0.10",
                                      "-a", TRUSEQ[0], "-A", TRUSEQ[1], "-o", trimmed[0], "-p", trimmed[1],
                                      "--json", work/"cutadapt.json", *prefix], work/"adapter.log")
        counts = [json.loads((work/k).read_text())["read_counts"] for k in ("prefix.json", "cutadapt.json")]
        if any(x["input"] != counts[0]["input"] or x["output"] != counts[0]["input"] for x in counts):
            raise ValueError("Cutadapt changed whole-library pair denominator")
        records = [dict(bytes=p.stat().st_size, sha256=digest(p)) for p in trimmed]
        saved = dict(settings=settings, stages=stages, input_pairs=counts[0]["input"], trimmed=records)
        (work/"qc.json").write_text(json.dumps(saved, indent=2)+"\n")
        for path in prefix:
            path.unlink()
        os.rename(work, directory)
        return saved


if __name__ == "__main__":
    from argparse import ArgumentParser
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("r1"); ap.add_argument("r2"); ap.add_argument("output"); ap.add_argument("--cutadapt",required=True)
    a=ap.parse_args()
    print(json.dumps(prepare_qc(a.r1,a.r2,a.output,cutadapt=a.cutadapt),indent=2))
