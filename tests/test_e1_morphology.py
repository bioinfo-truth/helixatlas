import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from helixatlas_sphere.errors import ValidationError
from helixatlas_sphere.morphology import digest, observe, unpack
from scripts.m1_4_e1_check import verify


class ObservationTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.left, self.right, self.out = (Path(temp.name) / x for x in ("1", "2", "out"))

    def write(self, pairs):
        for mate, file in enumerate((self.left, self.right)):
            file.write_text("".join(f"@m{i:016x}/{mate+1}\n{pair[mate]}\n+\n{'I'*150}\n"
                                    for i, pair in enumerate(pairs)))

    def test_loop_and_separate_mates(self):
        self.write([("A"*150, "A"*150), ("A"*150, "T"*150)])
        report = observe(self.left, self.right, self.out)
        self.assertEqual(report["components"], 2)
        self.assertEqual(report["cycle_scc"], 2)
        self.assertEqual(report["edges"]["distinct"], 2)
        self.assertEqual(report["edges"]["total"], 476)
        self.assertEqual(report["nodes"]["total"], 480)
        edges = np.load(self.out / "edges.npz")
        self.assertEqual(edges["occurrence"].tolist(), [357, 119])
        self.assertEqual(edges["support"].tolist(), [2, 1])
        self.assertEqual(verify(self.left, self.right, self.out)["pairs"], 2)

    def test_paths(self):
        stem = "ACGT"*18
        a, b = (stem + base + "G"*77 for base in "CT")
        pairs = [(a, b), (a, a), ("AC"*75, "GT"*75)]
        self.write(pairs)
        report = observe(self.left, self.right, self.out)
        for kind in ("fork", "join", "minor", "cycle"):
            self.assertGreater(report["windows"][kind]["matches"], 0)
        verify(self.left, self.right, self.out)
        index = dict(np.load(self.out / "index.npz"))
        paths = (self.out / "paths.tsv").read_text().splitlines()[1:]
        nodes = np.load(self.out / "nodes.npz")["code"]
        for code, p, pos in zip(nodes, index["path"], index["offset"], strict=True):
            self.assertEqual(unpack(code), paths[p].split("\t")[1][pos:pos+31])
        for i, ends in enumerate(np.load(self.out / "reads.npz")["node"]):
            for j, walk in enumerate(ends):
                replay = unpack(nodes[walk[0]]) + "".join(unpack(nodes[x])[-1] for x in walk[1:])
                self.assertEqual(replay, pairs[i][j])
        # Even a newly hashed bogus count must fail independent verification.
        file = self.out / "nodes.npz"
        table = dict(np.load(file))
        table["support"][0] += 1
        np.savez(file, **table)
        report["sha256"][file.name] = digest(file)
        (self.out / "report.json").write_text(json.dumps(report))
        with self.assertRaisesRegex(ValueError, "counts mismatch"):
            verify(self.left, self.right, self.out)

    def test_stop(self):
        self.write([("A"*150, "C"*150)]*2)
        with self.assertRaisesRegex(ValueError, "budget"):
            observe(self.left, self.right, self.out, 1)
        self.assertFalse((self.out / "report.json").exists())
        self.right.write_text(self.right.read_text().replace("0/2", "1/2"))
        with self.assertRaises(ValidationError):
            observe(self.left, self.right, self.out.parent / "second")

    def test_raw_metadata(self):
        self.write([("A"*150, "C"*150)])
        self.left.write_text(self.left.read_text().replace("/1", "/1 coordinate"))
        with self.assertRaisesRegex(ValueError, "invalid exact"):
            observe(self.left, self.right, self.out)

    def test_panel(self):
        from scripts.m1_4_e1_panel import plan, slice_pool

        panel = plan()
        self.assertEqual((panel["pool"], panel["total"]), (216868, 435209))
        self.assertEqual(panel["quotas"]["E1-M2"], [99248, 10659])
        pools = [list("abc"), list("def")]
        self.assertEqual(set(slice_pool(pools, [2, 1], bytes(32), "x")), set("abd"))
        with self.assertRaises(ValueError):
            slice_pool(pools, [4, 0], bytes(32), "x")

    def test_post_seal(self):
        from scripts.m1_4_e1_score import score

        self.write([("A"*150, "T"*150)])
        observe(self.left, self.right, self.out)
        truth = self.out.parent / "truth"
        truth.write_text(json.dumps(dict(source="x", raw_id="x_1_500_0:0:0_0:0:0_a",
                                         start0=0, end0=500, forward_mate=1,
                                         molecule="m0000000000000000")) + "\n")
        args = (self.left, self.right, self.out, digest(self.out / "report.json"),
                truth, {"x": "A"*500, "y": "A"*300+"C"*200})
        summary = score(*args)
        self.assertEqual(summary["edges"]["reference_mask"], {3: 2})
        self.assertEqual(summary["edges"]["observed_mask"], {1: 2})
        truth.write_text(truth.read_text().replace('"start0": 0', '"start0": 1'))
        with self.assertRaisesRegex(ValueError, "truth mismatch"):
            score(*args)
        file = self.out / "report.json"
        file.write_text(file.read_text() + " ")
        with self.assertRaisesRegex(ValueError, "seal changed"):
            score(*args)

    def test_simple_rejoin(self):
        import random

        rng = random.Random(188)
        a = "".join(rng.choices("ACGT", k=150))
        b = a[:70] + ("C" if a[70] == "A" else "A") + a[71:]
        self.write([(a, b)])
        window = observe(self.left, self.right, self.out)["windows"]["simple_rejoin"]
        self.assertEqual(window["matches"], 1)
        self.assertEqual(window["center"], a[39:70])
        self.assertEqual(window["join"], a[71:102])
        self.assertEqual(len(set(window["arm_paths"])), 2)
        verify(self.left, self.right, self.out)
        file = self.out / "index.npz"
        index = dict(np.load(file))
        index["offset"][np.flatnonzero(index["offset"] == 1)[0]] = 0
        np.savez(file, **index)
        report = self.out / "report.json"
        data = json.loads(report.read_text())
        data["sha256"][file.name] = digest(file)
        report.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "duplicate path position"):
            verify(self.left, self.right, self.out)

    def test_molecule_identity_is_library_local(self):
        from scripts.m1_4_e1_score import score

        self.write([("A"*150, "T"*150)]*2)
        observe(self.left, self.right, self.out)
        truth = self.out.parent / "truth"
        rows = [dict(source="x", raw_id="x_1_500_0:0:0_0:0:0_a", start0=0, end0=500,
                     forward_mate=1, molecule=f"m{i:016x}") for i in range(2)]
        args = (self.left, self.right, self.out, digest(self.out / "report.json"),
                truth, {"x": "A"*500, "y": "C"*500})
        truth.write_text("".join(json.dumps(row)+"\n" for row in rows))
        with self.assertRaisesRegex(ValueError, "duplicate physical molecule"):
            score(*args)
        rows[1]["raw_id"] = "x_1_500_0:0:0_0:0:0_b"
        truth.write_text("".join(json.dumps(row)+"\n" for row in rows))
        for _ in range(2):
            self.assertEqual(score(*args)["verified"]["pairs"], 2)

    def test_independent_summaries(self):
        self.write([("A"*150, "T"*150)])
        observe(self.left, self.right, self.out)
        file = self.out / "report.json"
        original = file.read_text()
        for group, key in [(None, "reads"), (None, "pairs"), (None, "excluded"),
                           (None, "paths"), (None, "path_bp")] + [
                (group, key) for group in ("nodes", "edges")
                for key in ("total", "distinct", "occurrence", "support")]:
            with self.subTest(group=group, key=key):
                report = json.loads(original)
                target = report[group] if group else report
                target[key] = {} if isinstance(target[key], dict) else target[key]+1
                file.write_text(json.dumps(report))
                with self.assertRaises(ValueError):
                    verify(self.left, self.right, self.out)

    def test_rehashed_path_corruption(self):
        self.write([("A"*150, "T"*150)])
        observe(self.left, self.right, self.out)
        file = self.out / "paths.tsv"
        file.write_text(file.read_text().replace("A"*31, "C"*31))
        report = self.out / "report.json"
        data = json.loads(report.read_text())
        data["sha256"][file.name] = digest(file)
        report.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "path sequence mismatch"):
            verify(self.left, self.right, self.out)
