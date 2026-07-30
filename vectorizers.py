"""Fixed-cost, reverse-complement-invariant read vectorizers."""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from scipy import sparse

from pilot import BASE_TO_BITS, ReadRecord, splitmix64


@dataclass(frozen=True)
class Channel:
    kind: str
    kmer: int
    dimension: int
    weight: float
    lag: int = 0


@dataclass(frozen=True)
class VectorizerSpec:
    name: str
    channels: tuple[Channel, ...]

    @property
    def dimension(self) -> int:
        return sum(channel.dimension for channel in self.channels)


def build_specs() -> tuple[VectorizerSpec, ...]:
    single = VectorizerSpec(
        name="single_k15",
        channels=(Channel("kmer", 15, 8192, 1.0),),
    )

    # Lightweight hybrid: 80% of squared norm for the fast k=15 backbone,
    # 20% for one relative-order channel. The split is 6144 + 2048 = 8192.
    lite_ordered = VectorizerSpec(
        name="k15_plus_order16_lite",
        channels=(
            Channel("kmer", 15, 6144, math.sqrt(0.8)),
            Channel("pair", 15, 2048, math.sqrt(0.2), lag=16),
        ),
    )

    multik_dimensions = (2730, 2731, 2731)
    multik_weight = math.sqrt(1 / 3)
    multik = VectorizerSpec(
        name="multi_k11_15_21",
        channels=tuple(
            Channel("kmer", kmer, dimension, multik_weight)
            for kmer, dimension in zip(
                (11, 15, 21),
                multik_dimensions,
                strict=True,
            )
        ),
    )

    # Half the squared norm is assigned to multi-scale composition and half
    # to relative-order channels. The total output dimension remains 8192.
    ordered_dimensions = (1365, 1365, 1366, 1365, 1365, 1366)
    composition_weight = math.sqrt(0.5 / 3)
    order_weight = math.sqrt(0.5 / 3)
    ordered_channels = [
        Channel("kmer", kmer, dimension, composition_weight)
        for kmer, dimension in zip(
            (11, 15, 21),
            ordered_dimensions[:3],
            strict=True,
        )
    ]
    ordered_channels.extend(
        Channel("pair", 15, dimension, order_weight, lag=lag)
        for lag, dimension in zip(
            (4, 16, 64),
            ordered_dimensions[3:],
            strict=True,
        )
    )
    ordered = VectorizerSpec(
        name="multi_k_plus_order",
        channels=tuple(ordered_channels),
    )
    return single, lite_ordered, multik, ordered


def oriented_kmer_codes(sequence: str, kmer: int) -> list[tuple[int, int]]:
    mask = (1 << (2 * kmer)) - 1
    forward = 0
    reverse = 0
    valid = 0
    codes: list[tuple[int, int]] = []
    for byte in sequence.encode("ascii"):
        bits = int(BASE_TO_BITS[byte])
        if bits > 3:
            forward = reverse = valid = 0
            continue
        forward = ((forward << 2) | bits) & mask
        reverse = (reverse >> 2) | ((3 - bits) << (2 * (kmer - 1)))
        valid += 1
        if valid >= kmer:
            codes.append((forward, reverse))
    return codes


def _pair_hash(
    left: tuple[int, int],
    right: tuple[int, int],
) -> int:
    forward_pair = (left[0], right[0])
    reverse_pair = (right[1], left[1])
    first, second = min(forward_pair, reverse_pair)
    mixed = splitmix64(first ^ 0xA0761D6478BD642F)
    return splitmix64(mixed ^ second ^ 0xE7037ED1A0B428DB)


def _add_hashed_feature(
    counts: dict[int, float],
    hashed: int,
    dimension: int,
) -> None:
    column = hashed % dimension
    sign = 1.0 if (hashed >> 63) == 0 else -1.0
    counts[column] += sign


def vectorize_reads(
    reads: list[ReadRecord],
    spec: VectorizerSpec,
) -> sparse.csr_matrix:
    indptr = [0]
    indices: list[int] = []
    data: list[float] = []
    offsets = np.cumsum(
        [0] + [channel.dimension for channel in spec.channels[:-1]]
    )
    required_kmers = sorted({channel.kmer for channel in spec.channels})

    for read in reads:
        code_cache = {
            kmer: oriented_kmer_codes(read.sequence, kmer)
            for kmer in required_kmers
        }
        for offset, channel in zip(offsets, spec.channels, strict=True):
            counts: dict[int, float] = defaultdict(float)
            codes = code_cache[channel.kmer]
            if channel.kind == "kmer":
                for forward, reverse in codes:
                    _add_hashed_feature(
                        counts,
                        splitmix64(min(forward, reverse)),
                        channel.dimension,
                    )
            elif channel.kind == "pair":
                if channel.lag <= 0:
                    raise ValueError("pair lag must be positive")
                for index in range(len(codes) - channel.lag):
                    _add_hashed_feature(
                        counts,
                        _pair_hash(
                            codes[index],
                            codes[index + channel.lag],
                        ),
                        channel.dimension,
                    )
            else:
                raise ValueError(f"Unknown channel kind: {channel.kind}")

            norm = math.sqrt(sum(value * value for value in counts.values()))
            if norm == 0:
                raise ValueError(
                    f"No valid {channel.kind} features in {read.name}"
                )
            scale = channel.weight / norm
            for column, value in sorted(counts.items()):
                indices.append(int(offset) + column)
                data.append(value * scale)
        indptr.append(len(indices))

    matrix = sparse.csr_matrix(
        (
            np.asarray(data, dtype=np.float32),
            np.asarray(indices, dtype=np.int32),
            np.asarray(indptr, dtype=np.int64),
        ),
        shape=(len(reads), spec.dimension),
    )
    return matrix
