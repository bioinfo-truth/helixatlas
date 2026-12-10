"""Build and independently verify the public #151 synthetic reference."""

from __future__ import annotations

import argparse
from hashlib import sha256, shake_256
from io import StringIO
import json
from pathlib import Path

from helixatlas_path.occurrence_index import reverse_complement
from helixatlas_sphere.fastq import iter_pairs


READ_LENGTH = 150
INSERT = 350
MATE_DELTA = INSERT - READ_LENGTH
K = 31
SHIFT_MIN, SHIFT_MAX = 1, 33
CONSTRAINTS = {
    "version": "xt2-sphere-151-local-domain-v1",
    "read_length": READ_LENGTH,
    "insert_bp": INSERT,
    "library_orientation": "FR",
    "origin": "seed R1 at offset 0 on the forward local walk",
    "domain": "one linear walk of window_length, 0-based half-open coordinates; exact full mates",
    "anchor_k": K,
    "directed_shift_range": [SHIFT_MIN, SHIFT_MAX],
}


# Case, pair and physical-fragment IDs were drawn once with secrets.token_hex(12).
# Keep the assignment here so generation can replay the published anonymous inputs.
FROZEN_IDENTIFIERS = {
    "fold": (
        "aed19dcc6948cd804491a9f0", "27011c2a496f3518ae19cd5b",
        {
            0: "bdf54255e1885e58628e1bfb",
            53: "5e3f92a477af6d6b6247ed66",
            109: "7312263117960eedc829dec8",
            166: "756e84f5bf45b633ab437416",
            226: "7cc2b6dee1a634c3571eee15",
            274: "964aa5ab126f6e9ecf67cd09",
            302: "00cbcd8294bfa8b24500b972",
        },
    ),
    "bridge": (
        "5c95142260e0d19b1f74e151", "bdb2afe71e1ad0ed0d33c8d5",
        {
            0: "bac423e324cfeb884d667c74",
            53: "5103cda0244d961a3d0d8df2",
            71: "05d0cd5f2394a83a37cc2bd9",
            152: "6ad4fe8a70b5ec15a121d98d",
        },
    ),
    "gap": (
        "c9b9e9f54ad0f5af0fd7bd1f", "1b588f9914f9212fb7cf31e1",
        {
            0: "8464746d5fe3a2156d4bd779",
            152: "23b55162ca9f61c5fe5ad785",
        },
    ),
}


def random_dna(key: str, length: int) -> str:
    stream = shake_256(f"xt2-sphere-151-v1/toy/{key}".encode("ascii")).digest(length)
    return "".join("ACGT"[byte & 3] for byte in stream)


def panel() -> tuple[dict, dict[str, tuple[str, str]], dict]:
    arm = random_dna("arm", 150)
    returning = reverse_complement(arm)
    returning = returning[:72] + {"A": "C", "C": "G", "G": "T", "T": "A"}[returning[72]] + returning[73:]
    definitions = (
        ("fold", arm + random_dna("turn", 152) + returning + random_dna("tail", 200),
         302, 652),
        ("bridge", random_dna("bridge", 502), 152, 502),
        ("gap", random_dna("gap", 704), 152, 704),
    )
    query = {"schema": "xt2-sphere-151-queries-v1", "constraints": CONSTRAINTS, "cases": []}
    reads, generation = {}, {}
    for key, template, target, window in definitions:
        case_id, pair_id, fragments = FROZEN_IDENTIFIERS[key]
        query["cases"].append({
            "case_id": case_id, "pair_id": pair_id, "seed_fragment": fragments[0],
            "fragments": sorted(fragments.values()), "window_length": window,
            "source": {"fragment": fragments[0], "mate": 1, "raw_offset": READ_LENGTH - K},
            "target": {"fragment": fragments[target], "mate": 1, "raw_offset": 0},
        })
        for start, fragment in fragments.items():
            reads[fragment] = (template[start:start + READ_LENGTH],
                               reverse_complement(template[start + MATE_DELTA:start + INSERT]))
        generation[pair_id] = {
            "recipe": key, "template_sha256": sha256(template.encode("ascii")).hexdigest(),
            "fragment_r1_starts": {fragment: start for start, fragment in fragments.items()},
            "target_minus_source_kmer_start": target - (READ_LENGTH - K),
        }
    query["cases"].sort(key=lambda case: case["pair_id"])
    return query, dict(sorted(reads.items())), generation


def encoded(value: object) -> bytes:
    return (json.dumps(value, sort_keys=True, indent=2) + "\n").encode("ascii")


def fastq_bytes(reads: dict[str, tuple[str, str]], mate: int) -> bytes:
    return "".join(f"@{fragment}/{mate}\n{pair[mate - 1]}\n+\n{'I' * READ_LENGTH}\n"
                   for fragment, pair in reads.items()).encode("ascii")


def placements(window: int, seed: str, reads: dict[str, tuple[str, str]]):
    """Enumerate every coordinate assignment, representing free bases symbolically."""
    def extend(mask: str, start: int, pair: tuple[str, str]) -> str | None:
        for offset, read in zip((start, start + MATE_DELTA), pair, strict=True):
            stop = offset + READ_LENGTH
            if any(base != "?" and base != observed
                   for base, observed in zip(mask[offset:stop], read, strict=True)):
                return None
            mask = mask[:offset] + read + mask[stop:]
        return mask

    def walk(mask: str, todo: list[str], starts: dict[str, int]):
        if not todo:
            yield starts, mask
            return
        fragment, *remaining = todo
        for start in range(window - INSERT + 1):
            extended = extend(mask, start, reads[fragment])
            if extended is not None:
                yield from walk(extended, remaining, {**starts, fragment: start})

    mask = extend("?" * window, 0, reads[seed])
    yield from walk(mask, sorted(reads.keys() - {seed}), {seed: 0})


def free_ranges(mask: str) -> list[list[int]]:
    ranges = []
    for index, base in enumerate(mask):
        if base == "?":
            if ranges and ranges[-1][1] == index:
                ranges[-1][1] += 1
            else:
                ranges.append([index, index + 1])
    return ranges


def witness_spans(starts: dict[str, int], left: int, stop: int) -> list[dict]:
    spans = []
    for fragment, start in sorted(starts.items()):
        for mate, offset in ((1, start), (2, start + MATE_DELTA)):
            if offset <= left and stop <= offset + READ_LENGTH:
                low, high = left - offset, stop - offset
                spans.append({"fragment": fragment, "mate": mate, "r1_start": start,
                              "raw_interval": [low, high] if mate == 1 else
                              [READ_LENGTH - high, READ_LENGTH - low],
                              "direction": "+" if mate == 1 else "-"})
    return spans


def bounded_conflicts(seed: str, target: str, reads: dict[str, tuple[str, str]],
                      left: int, right_offset: int) -> list[dict]:
    """One independently checkable base contradiction per possible target start."""
    conflicts = []
    for shift in range(SHIFT_MIN, SHIFT_MAX + 1):
        start = left + shift - right_offset
        for index, target_base in enumerate(reads[target][0]):
            position = start + index
            seed_mate = 1 if position < READ_LENGTH else 2
            seed_offset = position if seed_mate == 1 else position - MATE_DELTA
            if not 0 <= seed_offset < READ_LENGTH:
                continue
            seed_base = reads[seed][seed_mate - 1][seed_offset]
            if seed_base != target_base:
                conflicts.append({
                    "shift": shift, "target_r1_start": start, "position": position,
                    "target": {"fragment": target, "mate": 1, "raw_offset": index,
                               "forward_base": target_base},
                    "seed": {"fragment": seed, "mate": seed_mate,
                             "raw_offset": seed_offset if seed_mate == 1 else
                             READ_LENGTH - 1 - seed_offset, "forward_base": seed_base},
                })
                break
    return conflicts


def reference(prediction: Path) -> dict:
    query = json.loads((prediction / "queries.json").read_bytes())
    if query["constraints"] != CONSTRAINTS:
        raise ValueError("incorrect local-domain constraints")
    reads = {fragment: (r1.sequence, reverse_complement(r2.sequence))
             for _, fragment, r1, r2 in iter_pairs(prediction / "R1.fastq", prediction / "R2.fastq")}
    rows = {}
    for case in query["cases"]:
        seed, source, target = case["seed_fragment"], case["source"], case["target"]
        left = source["raw_offset"]
        domain_reads = {fragment: reads[fragment] for fragment in case["fragments"]}
        explanations = []
        for starts, mask in placements(case["window_length"], seed, domain_reads):
            right = starts[target["fragment"]] + target["raw_offset"]
            shift = right - left
            bounded = SHIFT_MIN <= shift <= SHIFT_MAX
            span = witness_spans(starts, left, right + K) if bounded else []
            explanations.append({
                "fragment_r1_starts": starts, "target_minus_source_kmer_start": shift,
                "in_directed_bound": bounded, "free_acgt_ranges": free_ranges(mask),
                "whole_bridge_witnesses": span,
            })
        if not explanations:
            raise ValueError(f"no seed-compatible placement: {case['case_id']}")
        conflicts = bounded_conflicts(seed, target["fragment"], domain_reads, left, target["raw_offset"])
        if all(not row["in_directed_bound"] for row in explanations):
            if len(conflicts) != SHIFT_MAX - SHIFT_MIN + 1:
                raise ValueError("out-of-bound case needs an independent witness at every bounded shift")
            verdict = "excluded_in_bound"
            basis = "Seed mates contradict the target at each indicated start."
        elif all(row["whole_bridge_witnesses"] for row in explanations):
            verdict = "supported_in_bound"
            basis = "Every compatible placement has raw whole-span bridge witnesses."
        else:
            verdict = "missing_bridge"
            basis = "An in-bound placement remains compatible with an unobserved bridge."
        rows[case["pair_id"]] = {
            "observable_verdict": verdict,
            "observable_scope": "Forward anchor join within the declared seed-window and shift bound",
            "basis": basis,
            "allowed_explanations": explanations,
            "independent_bounded_start_conflicts": conflicts,
            "placement_enumeration_complete": True,
        }
    files = {name: sha256((prediction / name).read_bytes()).hexdigest()
             for name in ("R1.fastq", "R2.fastq", "queries.json")}
    return {
        "schema": "xt2-sphere-151-reference-v1",
        "input_sha256": sha256(encoded(files)).hexdigest(),
        "denominator": len(rows),
        "reference": rows,
    }


def plot_points(panel_path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    plt.rcParams.update({"svg.hashsalt": "xt2-sphere-151-v1", "svg.fonttype": "none"})
    candidates = json.loads((panel_path / "prediction" / "candidates.json").read_bytes())
    scoring = json.loads((panel_path / "reference" / "reference.json").read_bytes())
    if candidates["input_sha256"] != scoring["input_sha256"]:
        raise ValueError("figure inputs have different hashes")
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.1), sharex=True, sharey=True, layout="constrained")
    for case, ax in zip(candidates["cases"], axes, strict=True):
        pair = case["pair"]
        row = scoring["reference"][pair["id"]]
        points = {(item["fragment"], item["mate"]): [1000 * x for x in item["xy"]]
                  for item in case["points"]}
        ordered_r1 = sorted(row["generation_relation"]["fragment_r1_starts"].items(), key=lambda x: x[1])
        if row["generation_relation"]["recipe"] == "fold":
            ax.plot(*zip(*(points[fragment, 1] for fragment, _ in ordered_r1)),
                    color="#717986", linewidth=1, linestyle=":", zorder=1)
        for mate, marker in ((1, "o"), (2, "x")):
            ax.scatter(*zip(*(xy for (_, index), xy in points.items() if index == mate)),
                       color="#717986", marker=marker, s=22, zorder=2)
        source, target = (points[end["fragment"], end["mate"]] for end in (pair["source"], pair["target"]))
        ax.annotate("", xy=target, xytext=source,
                    arrowprops={"arrowstyle": "->", "color": "#2455a4", "lw": 1.6}, zorder=3)
        ax.scatter(*source, marker="o", color="#2455a4", s=32, zorder=4)
        ax.scatter(*target, marker="s", color="#a53e13", s=26, zorder=4)
        ax.set_title(pair["id"])
        ax.set_xlabel("x (×10⁻³)")
        ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("y (×10⁻³)")
    svg = StringIO()
    fig.savefig(svg, format="svg", metadata={"Date": None})
    lines = (line.rstrip() for line in svg.getvalue().splitlines())
    (panel_path / "reference" / "points.svg").write_text("\n".join(lines) + "\n", encoding="utf-8")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("action", choices=("build", "check", "audit", "plot"))
    args = parser.parse_args()
    prediction = args.panel / "prediction"
    if args.action == "plot":
        plot_points(args.panel)
        return
    if args.action == "audit":
        print(encoded(reference(prediction)).decode("ascii"), end="")
        return
    query, reads, generation = panel()
    public_files = {"queries.json": encoded(query), "R1.fastq": fastq_bytes(reads, 1),
                    "R2.fastq": fastq_bytes(reads, 2)}
    if args.action == "build":
        prediction.mkdir(parents=True, exist_ok=True)
        for name, data in public_files.items():
            (prediction / name).write_bytes(data)
    for name, data in public_files.items():
        if (prediction / name).read_bytes() != data:
            raise SystemExit(f"generation replay differs: {prediction / name}")
    frozen = args.panel / "reference" / "reference.json"
    evidence = reference(prediction)
    expected = {"fold": "excluded_in_bound", "bridge": "supported_in_bound", "gap": "missing_bridge"}
    for pair_id, row in evidence["reference"].items():
        generated = generation[pair_id]
        if row["observable_verdict"] != expected[generated["recipe"]]:
            raise ValueError(f"intended evidence contrast is missing: {pair_id}")
        if not any(item["fragment_r1_starts"] == generated["fragment_r1_starts"]
                   for item in row["allowed_explanations"]):
            raise ValueError(f"generated placement missing: {pair_id}")
        row["generation_relation"] = generated
    data = encoded(evidence)
    if args.action == "build":
        frozen.parent.mkdir(parents=True, exist_ok=True)
        frozen.write_bytes(data)
    elif frozen.read_bytes() != data:
        raise SystemExit(f"reference replay differs: {frozen}")
    print(f"OK {frozen} sha256={sha256(data).hexdigest()}")


if __name__ == "__main__":
    main()
