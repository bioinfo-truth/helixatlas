"""Resident task lanes; each child is replaceable and only its parent commits results."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import json
import os
from pathlib import Path
import select
import subprocess
import sys
from time import monotonic
from uuid import uuid4

from scripts.fragment_whole_runstate import check_run_budget, encoded, rss_tree, stop_group, write_json


class Resident:
    def __init__(self, dest, logdir, lane, mode, origin_model):
        self.dest = dest
        self.logdir = logdir
        self.lane = lane
        self.mode = mode
        self.origin_model = origin_model
        self.process = None

    def start(self):
        self.logdir.mkdir(exist_ok=True)
        self.log = self.logdir / f"lane-{self.lane}-{uuid4().hex}.log"
        command = [sys.executable,"-m","scripts.fragment_whole_sample","_resident",str(self.dest),self.mode,self.origin_model]
        env = dict(os.environ,PYTHONHASHSEED="0",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
        with self.log.open("wb") as log:
            self.process = subprocess.Popen(command, stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                                           stderr=log,start_new_session=True,env=env)

    def close(self):
        if self.process is not None:
            stop_group(self.process)
            self.process.stdin.close()
            self.process.stdout.close()
            self.process = None

    def execute(self, attempts, request_path, seconds, memory):
        attempt = attempts / uuid4().hex
        attempt.mkdir()
        start = monotonic()
        if self.process is None:
            self.start()
        proc = self.process
        message = dict(request=str(request_path),output=str(attempt))
        peak = 0
        limit = None
        try:
            proc.stdin.write(encoded(message)+b"\n")
            proc.stdin.flush()
            while True:
                check_run_budget()
                peak = max(peak,rss_tree(proc.pid))
                if peak > memory or monotonic()-start > seconds:
                    limit = "worker_rss" if peak > memory else "worker_wall"
                    self.close()
                    break
                ready,_,_ = select.select([proc.stdout],[],[],0.25)
                if ready:
                    line = proc.stdout.readline()
                    if not line or json.loads(line) != message:
                        raise RuntimeError(f"Resident task failed, see {self.log}")
                    break
        except BaseException:
            self.close()
            raise
        metric = dict(wall_seconds=monotonic()-start,sampled_tree_peak_bytes=peak,
                      returncode=proc.returncode if limit else 0,limit=limit,lane=self.lane)
        write_json(attempt/"execution.json",metric)
        return attempt,metric


class Lanes:
    def __init__(self, dest, root, count, mode, origin_model):
        self.residents = [Resident(dest,root/"worker-logs",i,mode,origin_model) for i in range(count)]
        self.stack = ExitStack()
        self.executors = []
        for resident in self.residents:
            self.stack.callback(resident.close)
            self.executors.append(self.stack.enter_context(ThreadPoolExecutor(1)))

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return self.stack.__exit__(*args)

    def dispatch(self, jobs, run):
        futures = [self.executors[i].submit(run, value, self.residents[i]) for i,value in jobs]
        return [f.result() for f in futures]
