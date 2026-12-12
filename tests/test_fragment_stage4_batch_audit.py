import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from zlib import crc32

from scripts import fragment_stage4_batch_audit as batch
from scripts import fragment_stage4_phase_audit as legacy
from scripts.fragment_stage3_acceptance import sha


def identity(label):
    while crc32(label.encode()) % 8 == 0:
        label += "x"
    return label


def sam_pair(name, start, second, bases=(), *, reverse=False, contig="ctg"):
    records = []
    for pos, flag in ((start, 83 if reverse else 99), (second, 163 if reverse else 147)):
        seq = list("A" * 150)
        for site, base in bases:
            if pos <= site < pos + 150:
                seq[site - pos] = base
        records.append([name, str(flag), contig, str(pos), "60", "150M", "=", "0", "200",
                        "".join(seq), "I" * 150])
    return name, records[0], records[1], abs(second - start) + 150


class BatchAuditTests(unittest.TestCase):
    def setUp(self):
        self.temporary = TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.folder = Path(self.temporary.name) / "blind" / "0"
        self.folder.mkdir(parents=True)
        self.stage = Path(self.temporary.name) / "stage"
        self.panel = Path(self.temporary.name) / "panel.fa"
        self.seed1, self.seed2, self.unknown = map(identity, ("seed1", "seed2", "unknown"))
        self.bridge = identity("bridge")
        self.raw_paths = self.folder / "r1.fastq", self.folder / "r2.fastq"
        for path in self.raw_paths:
            path.write_text("")
        self.rows = {n: SimpleNamespace(pair_id=n, r1="A" * 150, r2="T" * 150,
                                      q1="I" * 150, q2="I" * 150)
                     for n in (self.seed1, self.seed2, self.unknown)}
        self.windows = {n: dict(seed=n, seed_insert=200, supported=[],
                               explanations=[dict(placements=[(n, (0, 50))])]) for n in self.rows}
        self.write("discovery.json", dict(windows=self.windows))
        self.write("score.json", dict(discovery_sha256=sha(self.folder / "discovery.json")))
        self.write("freeze.json", dict(files=list(map(str, self.raw_paths)),
            file_sha256={str(p): sha(p) for p in self.raw_paths},
            geometry=dict(minimum_insert=150, maximum_insert=500, minimum_start=-350, maximum_start=400)))
        phase = dict(sites=[9, 209], alleles=[["A", "C"], ["A", "C"]],
                     options=[dict(paths=[["A", "A"], ["C", "C"]], contradicted_by=[]),
                              dict(paths=[["A", "C"], ["C", "A"]], contradicted_by=[self.bridge])])
        base = dict(status="contraction_replayed", seeds=[self.seed1, self.seed2], sites=[9, 209],
                    removed=[self.bridge], restored_frames=[[50, False]], restored_phase=[phase])
        self.write("ablation.json", base)
        self.write("replay-0.json", base | dict(removed=[]))
        self.write("replay-1.json", base | dict(seeds=[self.seed1, self.unknown]))
        self.write("target-ablation.json", dict(status="no_eligible_phase"))
        self.names = ["ablation.json", "replay-0.json", "replay-1.json", "target-ablation.json"]
        self.anchor_records = [sam_pair(self.seed1, 1, 51), sam_pair(self.seed2, 51, 101)]
        self.stream = [sam_pair(self.bridge, 1, 201)]
        for index, (start, second, base) in enumerate(((1, 51, "A"), (2, 52, "A"), (3, 53, "C"),
                                                    (4, 54, "C"), (201, 251, "A"), (202, 252, "A"),
                                                    (203, 253, "C"), (204, 254, "C"))):
            self.stream.append(sam_pair(identity(f"m{index}"), start, second, ((10, base), (210, base))))
        self.seal()

    def write(self, name, value):
        (self.folder / name).write_text(json.dumps(value))

    def seal(self):
        self.ledger = self.folder.parent / "sealed-predictions.sha256"
        paths = [self.folder / "discovery.json", *(self.folder / n for n in self.names)]
        self.ledger.write_text("".join(f"{sha(p)}  {p}\n" for p in paths))

    def compare(self):
        state = dict(targets=set(), calls=0)

        def extraction(paths, destination, targets):
            state["targets"] = targets
            return (Path("extracted1"), Path("extracted2"))

        def mapping(panel, mates, threads):
            state["calls"] += 1
            if str(mates[0]) == "extracted1":
                yield from (record for record in self.anchor_records if record[0] in state["targets"])
            else:
                yield from self.stream

        mapper = SimpleNamespace(mapped_pairs=mapping)
        with patch.dict("sys.modules", {"mock_reference_calibration": mapper}), \
             patch.object(legacy, "record_alignment_input", extraction), \
             patch.object(batch, "record_alignment_input", extraction), \
             patch.object(batch, "load_ready", return_value=list(self.rows.values())), \
             patch("scripts.fragment_stage4_validation.inputs", return_value=(None, self.rows, None)):
            expected = {name: legacy.audit(self.stage, self.folder, self.panel, name) for name in self.names}
            state["calls"] = 0
            actual = batch.audit_batch(self.stage, self.folder, self.panel, self.names)
        self.assertEqual(actual, expected)
        self.assertEqual(state["calls"], 2)
        return actual

    def test_identical_outputs_share_one_anchor_and_one_full_stream(self):
        result = self.compare()
        self.assertEqual(result["ablation.json"]["status"], "raw_witnesses_verified")
        self.assertEqual(result["replay-0.json"]["unremoved_reference_bridge_ids"], [self.bridge])
        self.assertEqual(result["replay-1.json"], dict(status="reference_unresolved", seed_count=1))
        self.assertEqual(result["target-ablation.json"], dict(status="no_replayed_contraction"))

    def test_reverse_reference_and_complemented_calls_equal_legacy(self):
        self.anchor_records = [sam_pair(self.seed1, 301, 201, reverse=True),
                               sam_pair(self.seed2, 251, 151, reverse=True)]
        self.compare()

    def test_duplicate_starts_do_not_create_marginal_support(self):
        # Two different IDs at the same physical starts remain one independent start.
        self.stream.append(sam_pair(identity("duplicate-C"), 3, 53, ((10, "C"),)))
        result = self.compare()
        self.assertEqual(result["ablation.json"]["remaining_start_counts"][0]["C"], 2)

    def test_low_quality_bridge_base_is_not_an_observed_call(self):
        name, first, second, length = self.stream[0]
        first[10] = first[10][:9] + "!" + first[10][10:]
        result = self.compare()
        self.assertEqual(result["ablation.json"]["independently_placed_bridges"], {})

    def test_calibration_other_contig_and_out_of_geometry_are_excluded(self):
        excluded = next(f"exclude{i}" for i in range(100) if crc32(f"exclude{i}".encode()) % 8 == 0)
        self.stream.extend([sam_pair(excluded, 1, 201), sam_pair(identity("elsewhere"), 1, 201, contig="other"),
                            sam_pair(identity("far"), 2000, 2200), sam_pair(identity("insert"), 1, 1001)])
        result = self.compare()
        self.assertEqual(set(result["ablation.json"]["independently_placed_bridges"]), {self.bridge})

    def test_seal_change_is_rejected_before_reference_mapping(self):
        self.write("ablation.json", dict(status="changed"))
        with self.assertRaisesRegex(ValueError, "changed sealed"):
            batch.audit_batch(self.stage, self.folder, self.panel, self.names)

    def test_unknown_replay_and_duplicate_requests_rejected(self):
        self.write("unsealed.json", dict(status="no_eligible_phase"))
        with self.assertRaisesRegex(ValueError, "absent"):
            batch.audit_batch(self.stage, self.folder, self.panel, ["unsealed.json"])
        with self.assertRaisesRegex(ValueError, "duplicate replay"):
            batch.audit_batch(self.stage, self.folder, self.panel, [self.names[0]] * 2)

    def test_legacy_and_supplemental_output_names(self):
        self.assertEqual(batch.audit_filename("replay-123.json"), "audit-123.json")
        self.assertEqual(batch.audit_filename("target-ablation.json"), "target-raw-phase-audit.json")
        self.assertEqual(batch.audit_filename("case-3.json"), "case-3.audit.json")


if __name__ == "__main__":
    unittest.main()
