"""MPIT timed direct-transmission pilot CLI."""

import argparse
import json
from pathlib import Path
import sys

from .intake import SCHEMA
from .pilot import REVIEW, blank_qc, decode, make_lock, score_blind, seal
from .synthetic import generate


def save(path, record):
    with Path(path).open("x", encoding="utf-8") as target:
        target.write(json.dumps(record, sort_keys=True, indent=2, allow_nan=False) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    fixture = commands.add_parser("generate", help="generate synthetic packets")
    fixture.add_argument("--scenario", choices=("passing", "excess-drift", "failed-equivalence"), required=True)
    fixture.add_argument("--out", required=True)
    for command in ("blank-qc", "lock", "score", "decode"):
        entry = commands.add_parser(command)
        entry.add_argument("--out", required=True)
        if command != "decode":
            entry.add_argument("--input", required=True)
        if command in ("score", "decode"):
            entry.add_argument("--lock", required=True)
        if command == "decode":
            entry.add_argument("--scores", required=True)
            entry.add_argument("--key", required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "generate":
            generate(args.out, args.scenario)
            return 0
        if args.command in ("blank-qc", "lock"):
            operation = blank_qc if args.command == "blank-qc" else make_lock
            try:
                result = operation(args.input)
            except (KeyError, ValueError, TypeError) as error:
                kind = "blank_qc" if args.command == "blank-qc" else "lock"
                result = seal({"schema": SCHEMA, "review_commit": REVIEW, "kind": kind, "status": "stopped",
                               "stops": [{"code": "invalid_input_or_qc", "reason": str(error)}]})
        elif args.command == "score":
            result = score_blind(args.lock, args.input)
        else:
            result = decode(args.scores, args.lock, args.key)
        save(args.out, result)
    except (OSError, ValueError, KeyError, TypeError) as error:
        print(f"{args.command}: {error}", file=sys.stderr)
        return 2
    if result.get("status") == "stopped":
        print(f"stopped: {', '.join(stop['code'] for stop in result['stops'])}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
