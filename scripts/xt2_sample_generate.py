"""Generate the declared non-biological #141 panel. Never imported by prediction."""

import argparse
from collections import Counter
from pathlib import Path
from random import Random

from scripts.xt2_sample_contract import (
    CASE_COUNT, INSERT, LEFT, MAX_PAIRS, READ, RIGHT, SCHEMA, digest, encoded, validate,
)


def word(rng, count):
    return "".join(rng.choices("ACGT", k=count))


def reverse(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def panel(seed):
    sequences = Random(seed)
    identities = Random(seed ^ 0x9C4A7BC11108D553)
    cases = []
    left_pad, right_pad = word(sequences, 95), word(sequences, 95)

    def build(parts, metadata):
        fragments = []
        for template, starts in parts:
            for start in starts:
                span = template[start : start + INSERT]
                assert len(span) == INSERT
                fragments.append({
                    "fragment_id": f"{identities.getrandbits(128):032x}",
                    "r1": span[:READ], "r2": reverse(span[-READ:]), "q1": "I" * READ, "q2": "I" * READ,
                })
        identities.shuffle(fragments)
        cases.append(({"schema": SCHEMA, "fragments": fragments}, metadata))

    def closed(interior):
        return left_pad + LEFT + interior + RIGHT + right_pad

    def starts(number):
        return sequences.sample(range(40, 89), number)

    repeat = word(sequences, 44)
    repeated = closed(word(sequences, 39) + repeat + word(sequences, 23) + repeat + word(sequences, 18))
    depth = starts(40)
    for count, name, offsets in (
        (5, "1x", depth[:5]), (10, "2x", depth[:10]), (20, "4x", depth[:20]),
        (40, "8x", depth), (20, "4x_recurrent_starts", depth[:5] * 4),
    ):
        build([(repeated, offsets)], {
            "family": "repeat-depth", "stratum": name, "axis": "depth",
            "physical_fragments": count, "truth": "single", "observability": "closed",
        })

    backbone = word(sequences, 170)

    def allele(sequence, offset, base):
        return sequence[:offset] + base + sequence[offset + 1 :]

    # Same backbone and physical N. Each extra bubble creates a genuine split/rejoin.
    alternative_bases = ["".join(base for base in "ACGT" if base != backbone[offset])[0]
                         for offset in (37, 118)]
    alternatives = [closed(backbone), closed(allele(backbone, 37, alternative_bases[0])),
                    closed(allele(backbone, 118, alternative_bases[1]))]
    scheduled = starts(48)
    for index, proportions in enumerate(((48,), (24, 24), (16, 16, 16)), start=1):
        cursor = 0
        parts = []
        for template, count in zip(alternatives[:index], proportions, strict=True):
            parts.append((template, scheduled[cursor : cursor + count]))
            cursor += count
        build(parts, {
            "family": "near-neighbour-complexity", "stratum": f"{index}_carriers",
            "axis": "complexity", "physical_fragments": 48,
            "truth": "single" if index == 1 else "multi", "observability": "closed",
        })

    common = word(sequences, 170)
    rare = common[:82] + word(sequences, 24) + common[106:]
    build([(closed(common), starts(49) + starts(12)), (closed(rare), starts(3))], {
        "family": "low-frequency", "stratum": "3_of_64", "axis": None,
        "physical_fragments": 64, "truth": "multi", "observability": "closed",
    })

    # Same physical sequences and qualities under two hidden compositions.
    # A repeat plus an unobserved gap is one legal single carrier. Two separately
    # observed islands give a legal alternative. The predictors see no flank tags.
    island_a, island_b = word(sequences, 380), word(sequences, 380)
    offsets_a, offsets_b = [8, 14, 39, 47, 76], [18, 51, 82]
    bridge = word(sequences, 90)
    single = island_a + bridge + island_b + bridge + island_a
    build([(single, offsets_a + [len(island_a) + len(bridge) + offset for offset in offsets_b])], {
        "family": "unmarked-islands", "stratum": "same_observation", "axis": None,
        "physical_fragments": 8, "truth": "single", "observability": "equivalent",
    })
    build([(island_a, offsets_a), (island_b, offsets_b)], {
        "family": "unmarked-islands", "stratum": "same_observation", "axis": None,
        "physical_fragments": 8, "truth": "multi", "observability": "equivalent",
    })

    assert len(cases) == CASE_COUNT
    assert Counter((row["r1"], row["r2"]) for row in cases[-2][0]["fragments"]) == Counter(
        (row["r1"], row["r2"]) for row in cases[-1][0]["fragments"]
    )
    identities.shuffle(cases)
    return [(f"{identities.getrandbits(128):032x}", payload, truth) for payload, truth in cases]


def freeze(destination, seed):
    destination.mkdir(exist_ok=True)
    inputs = destination / "input"
    inputs.mkdir()
    manifest, scoring = [], {}
    for identity, payload, truth in panel(seed):
        assert len(validate(payload)) == truth["physical_fragments"] <= MAX_PAIRS
        raw = encoded(payload)
        (inputs / (identity + ".json")).write_bytes(raw)
        manifest.append({"id": identity, "sha256": digest(raw)})
        scoring[identity] = truth
    manifest.sort(key=lambda item: item["id"])
    manifest_bytes = encoded({"schema": SCHEMA, "samples": manifest})
    (destination / "manifest.json").write_bytes(manifest_bytes)
    (destination / "scoring.json").write_bytes(encoded({
        "schema": SCHEMA, "input_manifest_sha256": digest(manifest_bytes),
        "seed": seed, "samples": scoring,
    }))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--seed", type=int, default=14120261210)
    args = parser.parse_args()
    freeze(args.destination, args.seed)
