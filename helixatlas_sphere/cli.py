"""Command-line interface for lossless oriented sphere-flow observations."""

from __future__ import annotations

import argparse
import json
import sys

from .errors import SphereFlowError
from .flow import build_flow, validate_flow
from .store import decode_store, encode_fastq, validate_store


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m helixatlas_sphere.cli", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    encode = commands.add_parser("encode", help="encode paired FASTQ into a lossless store")
    encode.add_argument("--r1", required=True)
    encode.add_argument("--r2", required=True)
    encode.add_argument("--output", required=True)
    encode.add_argument("--k", type=int, default=31)
    encode.add_argument("--library-orientation", choices=("FR", "RF", "FF", "RR", "unknown"), default="unknown")
    encode.add_argument("--insert-min", type=int)
    encode.add_argument("--insert-max", type=int)
    encode.add_argument("--insert-mean", type=float)
    encode.add_argument("--max-pairs", type=int)
    validate = commands.add_parser("validate", help="validate a lossless observation store")
    validate.add_argument("--store", required=True)
    decode = commands.add_parser("decode", help="decode a store into paired FASTQ")
    decode.add_argument("--store", required=True)
    decode.add_argument("--r1", required=True)
    decode.add_argument("--r2", required=True)
    flow = commands.add_parser("build-flow", help="build sparse observed node/edge/pair-link indexes")
    flow.add_argument("--store", required=True)
    flow.add_argument("--output", required=True)
    flow.add_argument("--batch-pairs", type=int, default=8192)
    check_flow = commands.add_parser("validate-flow", help="validate a sparse flow index")
    check_flow.add_argument("--flow", required=True)
    check_flow.add_argument("--store")
    return parser


def main() -> None:
    args = _parser().parse_args()
    try:
        if args.command == "encode":
            result = encode_fastq(
                args.r1,
                args.r2,
                args.output,
                k=args.k,
                library_orientation=args.library_orientation,
                insert_min=args.insert_min,
                insert_max=args.insert_max,
                insert_mean=args.insert_mean,
                max_pairs=args.max_pairs,
            )
        elif args.command == "validate":
            result = validate_store(args.store)
        elif args.command == "decode":
            result = decode_store(args.store, args.r1, args.r2)
        elif args.command == "build-flow":
            result = build_flow(args.store, args.output, batch_pairs=args.batch_pairs)
        else:
            result = validate_flow(args.flow, args.store)
    except (SphereFlowError, OSError, ValueError) as error:
        print(json.dumps({"status": "error", "error": str(error)}, sort_keys=True), file=sys.stderr)
        raise SystemExit(2) from error
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
