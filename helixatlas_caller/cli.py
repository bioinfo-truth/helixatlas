"""Command-line interface for the frozen HelixAtlas strain caller."""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
from pathlib import Path

from . import __version__
from .caller import InputValidationError, ReleaseIntegrityError, analyze_fastq, validate_release
from .monitoring import summarize_results


def _emit(payload: dict, output: str) -> None:
    rendered = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if output == "-":
        sys.stdout.write(rendered)
        return
    destination = Path(output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(prefix=f".{destination.name}.", dir=destination.parent)
    try:
        with os.fdopen(descriptor, "w") as handle:
            handle.write(rendered)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, destination)
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="helixatlas-strain-caller")
    subparsers = parser.add_subparsers(dest="command", required=True)
    call = subparsers.add_parser("call", help="call HDE04/HDE06 from paired FASTQ")
    call.add_argument("--r1", required=True)
    call.add_argument("--r2", required=True)
    call.add_argument(
        "--reporting-target-depth",
        type=float,
        help="abundance reporting floor, not an estimate of unknown true abundance",
    )
    call.add_argument("--estimated-substitution-error", type=float)
    call.add_argument("--estimated-insert-size", type=int)
    call.add_argument("--context", choices=("outside_background", "opposite_neighborhood_10x"))
    call.add_argument("--marker-database")
    call.add_argument("--release-spec")
    call.add_argument("--output", default="-")
    subparsers.add_parser("validate-release", help="verify frozen artifact checksums")
    subparsers.add_parser("version", help="print release version")
    monitor = subparsers.add_parser("monitor", help="summarize a JSONL result stream")
    monitor.add_argument("--input", required=True)
    monitor.add_argument("--baseline")
    monitor.add_argument("--maximum-unsupported-fraction", type=float, default=0.10)
    monitor.add_argument("--maximum-absolute-call-rate-shift", type=float, default=0.20)
    monitor.add_argument("--output", default="-")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        if args.command == "version":
            sys.stdout.write(__version__ + "\n")
        elif args.command == "validate-release":
            _emit(validate_release(), "-")
        elif args.command == "call":
            kwargs = {}
            if args.marker_database:
                kwargs["marker_database"] = args.marker_database
            if args.release_spec:
                kwargs["release_spec"] = args.release_spec
            result = analyze_fastq(
                args.r1,
                args.r2,
                reporting_target_depth=args.reporting_target_depth,
                estimated_substitution_error=args.estimated_substitution_error,
                estimated_insert_size=args.estimated_insert_size,
                context=args.context,
                **kwargs,
            )
            _emit(result, args.output)
        else:
            records = [json.loads(line) for line in Path(args.input).read_text().splitlines() if line.strip()]
            baseline = json.loads(Path(args.baseline).read_text()) if args.baseline else None
            result = summarize_results(
                records,
                baseline=baseline,
                maximum_unsupported_fraction=args.maximum_unsupported_fraction,
                maximum_absolute_call_rate_shift=args.maximum_absolute_call_rate_shift,
            )
            _emit(result, args.output)
        return 0
    except (InputValidationError, ReleaseIntegrityError, ValueError, OSError, json.JSONDecodeError) as error:
        sys.stderr.write(json.dumps({"error": type(error).__name__, "message": str(error)}, sort_keys=True) + "\n")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
