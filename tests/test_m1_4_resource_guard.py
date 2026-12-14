import os
import subprocess
import sys
import threading
import unittest
from unittest.mock import Mock, patch

from scripts.m1_4_guard_linux import counters, _GATE, _WATCH, _Leaf
from scripts.m1_4_resource_guard import Guard, Library, Stopped, SECOND

A = Library("A", (("build", ("build",)), ("seal", ("seal",))), ("verify",))
B = Library("B", (("replay", ("replay",)),), ("verify-B",))


class Fake:
    def __init__(self):
        self.ns = 0
        self.count = 3
        self.current = 1 << 30
        self.live = False
        self.started = []
        self.pending = None
        self.term = Mock(side_effect=self.clear)
        self.force = Mock(side_effect=self.clear)
        self.healthy = True
        self.injected = None
        self.claim = Mock()

    def clear(self):
        self.live = False

    def check_identity(self):
        if not self.healthy:
            raise ConnectionError("disconnected")

    def events(self):
        return dict(max=self.count, high=1)

    def metrics(self):
        return dict(current=self.current, peak=4 << 30, anon=10, file=20,
                    kernel=None, rss=50, disk_free=500)

    def populated(self):
        return self.live

    def prepare(self, command):
        self.pending, = command
        self.live = True

    def release(self):
        self.started.append(self.pending)

    def result(self):
        return None if self.live else 0

    def wait(self, ms):
        assert 0 < ms <= 100
        self.pause(ms)
        self.clear()

    def pause(self, ms):
        self.ns += ms * 10**6

    def terminate(self, expired, sent):
        self.term()
        sent()

    def kill(self):
        self.force()


class GuardTests(unittest.TestCase):
    def setUp(self):
        self.f = Fake()
        self.guard = Guard(self.f, clock=lambda: self.f.ns)

    def records(self, event):
        return [r for r in self.guard.log if r["event"] == event]

    def stopped(self, launches=(), reason=""):
        with self.assertRaisesRegex(Stopped, reason):
            self.guard.run((A, B))
        with self.assertRaisesRegex(Stopped, "spent"):
            self.guard.run((B,))
        self.assertEqual(self.f.started, list(launches))
        self.assertEqual(len(self.records("latched")), 1)
        self.assertEqual(self.records("empty")[0]["populated"], 0)

    def test_normal_and_stage_maxima(self):
        self.guard.run((A, B))
        self.assertEqual(self.f.started, ["build", "seal", "verify", "replay", "verify-B"])
        self.assertEqual(len(self.records("complete")), 5)
        for row in self.records("sample"):
            self.assertEqual(row["missing"], ["kernel"])
            self.assertEqual(row["values"]["peak"], 4 << 30)
            self.assertNotIn("peak", row["sampled_max"])
            self.assertEqual(row["sampled_max"]["current"], 1 << 30)
        self.f.term.assert_not_called()

    def test_baseline_recheck_and_bad_counters(self):
        for bad in (4, 2, None, -1, True):
            with self.subTest(bad=bad):
                self.setUp()
                self.f.events = Mock(side_effect=[{"max": 3}, {"max": bad}])
                self.stopped()

    def test_mid_stage_event_and_jump(self):
        for delta in (1, 22):
            with self.subTest(delta=delta):
                self.setUp()
                def wake(ms):
                    self.f.injected = self.f.ns
                    self.f.count += delta
                    self.f.pause(17)
                self.f.wait = wake
                self.stopped(["build"], "memory limit")
                self.assertEqual(self.records("events")[-1]["delta"]["max"], delta)
                self.assertEqual(self.records("detected")[0]["ns"] - self.f.injected, 17000000)
                self.f.term.assert_called_once()
                self.f.force.assert_not_called()

    def test_handoff_event(self):
        def events():
            if self.f.started[-1:] == ["verify"] and not self.f.live:
                self.f.count += 1
            return {"max": self.f.count}
        self.f.events = events
        self.stopped(["build", "seal", "verify"], "memory limit")

    def test_switch_threshold_and_missing(self):
        for current in (None, (1 << 30) + 1):
            with self.subTest(current=current):
                self.setUp()
                self.f.current = current
                self.stopped(["build", "seal", "verify"], "handoff")
        self.setUp()
        self.f.current = 100
        Guard(self.f, switch_bytes=100).run((A, B))

    def test_switch_rechecked_after_attach(self):
        def prepare(cmd):
            self.f.pending, = cmd
            self.f.live = True
            if self.f.pending == "replay":
                self.f.current += 1
        self.f.prepare = prepare
        self.stopped(["build", "seal", "verify"], "handoff")

    def test_membership_rechecked_before_signal(self):
        leaf = object.__new__(_Leaf)
        leaf._members = Mock(side_effect=[{123456789}, set()])
        with patch("os.pidfd_open", return_value=91), patch("os.close") as close, \
                patch("signal.pidfd_send_signal") as send:
            leaf.terminate(lambda: False, Mock())
            send.assert_not_called()
            close.assert_called_once_with(91)

    def test_gate_identity_lost_before_release(self):
        pid = 100000001
        for members, status in ((set(), None), ({pid + 1}, None),
                                ({pid, pid + 1}, None), ({pid}, 1)):
            with self.subTest(members=members, status=status):
                self.setUp()
                leaf = object.__new__(_Leaf)
                leaf.fd = 91
                leaf.path = Mock()
                leaf.watch = Mock()
                leaf.watch.poll.return_value = None
                child = Mock(pid=pid)
                child.poll.return_value = status
                snapshot = set()

                def spawn(*args, **kwargs):
                    snapshot.add(pid)
                    return child

                def sample():
                    if leaf.pending:
                        snapshot.clear()
                        snapshot.update(members)
                    return Fake.metrics(self.f)

                leaf._members = snapshot.copy
                self.f.metrics = sample
                self.f.prepare = lambda cmd: leaf.prepare(("/in", "/out", "/usr/bin/true"))
                self.f.check_identity = leaf.check_identity
                self.f.release = leaf.release
                with patch("os.fstat"), patch("os.path.samestat", return_value=True), \
                        patch("subprocess.Popen", side_effect=spawn):
                    self.stopped(reason="lost gate identity")
                self.assertFalse(self.records("launch"))
                child.stdin.write.assert_not_called()
                child.stdin.close.assert_called_once()
                child.wait.assert_called_once()

    def test_membership_changes_at_release(self):
        leaf = object.__new__(_Leaf)
        leaf.child = Mock(pid=100000001)
        leaf.child.poll.return_value = None
        leaf.pending = True
        leaf.fd = 91
        leaf.path = Mock()
        leaf.watch = Mock()
        leaf.watch.poll.return_value = None
        leaf._members = Mock(side_effect=[{leaf.child.pid}, set()])
        with patch("os.fstat"), patch("os.path.samestat", return_value=True):
            leaf.check_identity()
            with self.assertRaisesRegex(RuntimeError, "lost gate identity"):
                leaf.release()
        leaf.child.stdin.write.assert_not_called()
        leaf.child.stdin.close.assert_called_once()
        leaf.child.wait.assert_called_once()

    def test_empty_leaf_does_not_prove_rejected_gate_exit(self):
        leaf = object.__new__(_Leaf)
        leaf.child = Mock()
        leaf.child.wait.side_effect = subprocess.TimeoutExpired("gate", 0.1)
        leaf.child.poll.side_effect = [None, 125]
        leaf._read = Mock(return_value="populated 0")
        leaf._reject()
        self.assertTrue(leaf.populated())
        self.assertFalse(leaf.populated())

    def test_slow_member_snapshots(self):
        leaf = object.__new__(_Leaf)

        def snapshot():
            self.f.pause(300)
            return set(range(100000001, 100000006))

        leaf._members = Mock(side_effect=snapshot)
        self.f.wait = lambda ms: setattr(self.f, "count", 4)
        self.f.terminate = leaf.terminate
        times = []
        with patch("os.pidfd_open", return_value=91), patch("os.close"), \
                patch("signal.pidfd_send_signal", side_effect=lambda *args: times.append(self.f.ns)):
            self.stopped(["build"], "memory limit")
        self.assertEqual(leaf._members.call_count, 2)
        self.assertEqual(times, [600000000] * 5)
        self.assertEqual(self.records("term_requested")[0]["ns"], 0)
        self.assertEqual([r["ns"] for r in self.records("term")], times)
        self.assertEqual(self.records("kill_sent")[0]["ns"], SECOND)
        self.assertEqual(self.records("empty")[0]["ns"], SECOND)

    def test_timer_kills_during_blocking_scan(self):
        killed = threading.Event()
        self.f.wait = lambda ms: setattr(self.f, "count", 4)

        def force():
            self.f.clear()
            killed.set()

        def blocked():
            # Only the independent timer can unblock this snapshot.
            if not killed.wait(timeout=3):
                raise TimeoutError("scan blocked escalation")
            return {100000001}

        leaf = object.__new__(_Leaf)
        leaf._members = blocked
        self.f.terminate = leaf.terminate
        self.f.force.side_effect = force
        with patch("os.pidfd_open") as pin:
            self.stopped(["build"], "memory limit")
        pin.assert_not_called()
        self.assertFalse(self.records("term_error"))
        self.assertFalse(self.records("term"))
        self.f.force.assert_called_once()

    def test_attach_race(self):
        def prepare(cmd):
            self.f.live = True
            self.f.count += 1
        self.f.prepare = prepare
        self.stopped(reason="memory limit")

    def test_release_window(self):
        def release():
            self.f.started.append(self.f.pending)
            self.f.count += 1
        self.f.release = release
        self.stopped(["build"], "memory limit")

    def test_lost_watchdog(self):
        self.f.wait = lambda ms: setattr(self.f, "healthy", False)
        self.stopped(["build"], "disconnected")

    def test_read_failure(self):
        self.f.wait = lambda ms: setattr(self.f, "events", Mock(side_effect=OSError("read")))
        self.stopped(["build"], "read")

    def test_escalation_and_empty_confirmation(self):
        self.f.term.side_effect = None
        self.f.wait = lambda ms: setattr(self.f, "count", 25)
        self.stopped(["build"])
        self.f.force.assert_called_once()
        start = self.records("term")[0]["ns"]
        self.assertEqual(self.records("kill")[0]["ns"] - start, SECOND)
        self.assertEqual(self.records("empty")[0]["ns"] - start, SECOND)

    def test_failed_cleanup_never_reports_empty(self):
        self.f.term.side_effect = self.f.force.side_effect = None
        self.f.wait = lambda ms: setattr(self.f, "count", 25)
        with self.assertRaisesRegex(Stopped, "cleanup unverified"):
            self.guard.run((A, B))
        self.assertFalse(self.records("empty"))
        self.assertEqual(self.f.started, ["build"])

    def test_seal_mismatch(self):
        self.f.result = lambda: None if self.f.live else int(self.f.pending == "verify")
        self.stopped(["build", "seal", "verify"], "worker failure")

    def test_descendant_survives(self):
        self.f.result = lambda: 0
        self.stopped(["build"], "surviving")

    def test_counter_format(self):
        self.assertEqual(counters("max 22\noom 0\n"), {"max": 22, "oom": 0})
        for bad in ("max 1\nmax 2", "max -1", "max", "max NaN"):
            with self.assertRaises(ValueError):
                counters(bad)

    def test_gate_and_watchdog_pipe(self):
        for permit in (False, True):
            r, w = os.pipe()
            try:
                gate = subprocess.run([sys.executable, "-ISB", "-c", _GATE, str(w),
                                       "/usr/bin/true"], input=b"G" if permit else b"",
                                      pass_fds=(w,), timeout=3)
                self.assertEqual(gate.returncode, 0 if permit else 125)
                subprocess.run([sys.executable, "-ISB", "-c", _WATCH, str(w)],
                               input=b"D" if permit else b"", pass_fds=(w,), check=True, timeout=3)
            finally:
                os.close(w)
            with os.fdopen(r, "rb") as stream:
                self.assertEqual(stream.read(), b"" if permit else b"1")
