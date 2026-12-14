"""One-shot, outside-the-leaf stage controller. See resource-guard-195.md."""
from dataclasses import dataclass
from threading import Lock, Timer
from time import monotonic_ns

FIELDS = ("current", "peak", "anon", "file", "kernel", "rss", "disk_free")
SECOND = 10**9


@dataclass(frozen=True)
class Library:
    name: str
    stages: tuple[tuple[str, tuple[str, ...]], ...]
    verify: tuple[str, ...]  # isolated digest check, zero only on a matching seal


class Stopped(RuntimeError):
    pass


class Guard:
    """The event loop is the only launch authority. All provider calls are bounded."""

    def __init__(self, group, *, switch_bytes=1 << 30, clock=monotonic_ns):
        if type(switch_bytes) is not int or switch_bytes < 0:
            raise ValueError("invalid handoff limit")
        self.group = group
        self.limit = switch_bytes
        self.now = clock
        self.log = []
        self._lock = Lock()
        self._used = False
        self._last = self._base = None
        self._stage = None
        self._maxima = {}
        self._previous = None

    def _record(self, event, **values):
        self.log.append(dict(event=event, ns=self.now(), stage=self._stage, **values))

    def _check(self):
        self.group.check_identity()
        events = self.group.events()
        at = self.now()
        if "max" not in events or any(type(n) is not int or n < 0 for n in events.values()):
            raise Stopped("invalid memory.events")
        if self._base is None:
            self._base = events.copy()
        previous = self._last or self._base
        delta = {k: n - self._base[k] for k, n in events.items() if k in self._base}
        self._record("events", read_ns=at, delta=delta, counts=events.copy(),
                     gap_ns=None if self._previous is None else at - self._previous)
        self._previous = at
        if events.keys() != previous.keys() or any(events[k] < previous[k] for k in previous):
            raise Stopped("counter regression")
        self._last = events.copy()
        if any(delta.get(k, 0) for k in ("max", "oom", "oom_kill", "oom_group_kill")):
            raise Stopped("memory limit")

    def _metrics(self):
        data = self.group.metrics()
        missing = [k for k in FIELDS if data.get(k) is None]
        for key in FIELDS:
            if key not in missing and key != "peak":
                self._maxima[key] = max(self._maxima.get(key, 0), data[key])
        self._record("sample", values=data, missing=missing, sampled_max=self._maxima.copy())
        return data

    def _sample(self, switching=False):
        data = self._metrics()
        self._check()
        if switching and (data.get("current") is None or not 0 <= data["current"] <= self.limit):
            raise Stopped("handoff current")

    def _stage_run(self, library, name, command, switching):
        self._stage = (library, name)
        self._maxima = {}
        self._check()
        if self.group.populated():
            raise Stopped("unexpected member")
        self._sample(switching)
        self.group.prepare(command)  # attach only a blocked trampoline
        self._sample(switching)
        self.group.release()
        self._record("launch")
        self._check()
        while True:
            result = self.group.result()
            if result is not None:
                self._record("worker_exit", code=result)
                self._check()
                if result != 0 or self.group.populated():
                    raise Stopped("worker failure or surviving descendants")
                self._sample()
                self._record("complete", populated=0)
                return
            self.group.wait(100)
            self._check()
            self._sample()

    def _drain(self, deadline):
        while self.group.populated():
            remaining = deadline - self.now()
            if remaining <= 0:
                return False
            self.group.pause(min(10, (remaining + 999999) // 1000000))
        self._record("empty", populated=0)
        return True

    def _stop(self):
        deadline = self.now() + SECOND
        self._record("term_requested", deadline_ns=deadline)
        forced = False
        errors = []

        def force():
            nonlocal forced
            forced = True
            self._record("kill")
            try:
                self.group.kill()
                self._record("kill_sent")
            except Exception as error:
                errors.append(error)

        # A slow membership read must not own the escalation deadline. Join the
        # timer before synchronous fallback or leaf teardown so kill runs once.
        timer = Timer(max(0, deadline - self.now()) / SECOND, force)
        empty = False
        try:
            timer.start()
            try:
                self.group.terminate(lambda: forced or self.now() >= deadline,
                                     lambda: self._record("term"))
                empty = self._drain(deadline)
            finally:
                timer.cancel()
                timer.join()
        except Exception as error:
            self._record("term_error", reason=str(error))
        if not empty and not forced:
            force()
        if errors:
            raise errors[0]
        if not empty and not self._drain(self.now() + SECOND):
            raise Stopped("group still populated")

    def run(self, libraries):
        with self._lock:
            if self._used:
                raise Stopped("spent guard")
            self._used = True
        self.group.claim()
        try:
            self._check()
            self._check()
            for index, library in enumerate(libraries):
                if not library.stages or not library.verify:
                    raise Stopped("missing stages or seal verifier")
                for number, (name, command) in enumerate(library.stages):
                    self._stage_run(library.name, name, command, index > 0 and number == 0)
                self._stage_run(library.name, "verify", library.verify, False)
            self._check()
        except BaseException as error:
            self._record("detected", reason=str(error))
            self._record("latched")
            try:
                self._stop()
            except BaseException as cleanup:
                self._record("unverified", reason=str(cleanup))
                raise Stopped("cleanup unverified") from cleanup
            try:
                self._metrics()
            except Exception as failure:
                self._record("missing", fields=FIELDS, reason=str(failure))
            raise Stopped(str(error)) from error
