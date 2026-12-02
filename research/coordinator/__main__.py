"""Local command-line interface for MPIT research coordination."""

import argparse
from datetime import date
from io import BytesIO
import json
from pathlib import Path
import sqlite3
import sys
from zipfile import BadZipFile

from . import handoff, plan, schema
from .store import Store


def read_record(filename):
    return schema.load_json(Path(filename).read_bytes())


def package(store, request, repo, folder):
    manifest, payload = handoff.prepare(store, request, repo)
    target = Path(folder).resolve()
    name = f'{manifest["task"]}-{manifest["experiment"]}-{manifest["audience"]}-v{manifest["version"]}'
    target = target / name
    data = handoff.zip_bytes(manifest, payload)
    handoff.verify(BytesIO(data))
    with store.connect(write=True) as db:
        schema.require(store.latest(db, "package", name) is None, "handoff version already drafted")
        # Recheck approvals in the locked transaction before creating the draft.
        for approval in [request["revision_approval"], *request["approvals"]]:
            schema.require(store.latest(db, "revocation", approval) is None, "approval revoked")
        target.mkdir(parents=True, exist_ok=False)
        (target / "handoff.zip").write_bytes(data)
        (target / "prompt.md").write_text(handoff.prompt(manifest), encoding="utf-8")
        store.append(db, "package", name, {"sha256": schema.sha256(data), "manifest": manifest})
    return {"draft": str(target), "archive_sha256": schema.sha256(data)}


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--db", default="runs/coordination/journal.sqlite3")
    cmd = cli.add_subparsers(dest="command", required=True)
    for kind in ("init", "workspaces", "board"):
        cmd.add_parser(kind)
    for kind in ("task", "experiment", "finding", "approve", "approve-revision", "pack"):
        entry = cmd.add_parser(kind)
        entry.add_argument("record")
        if kind in ("experiment", "approve-revision", "pack"):
            entry.add_argument("--repo", default=".")
        if kind == "pack":
            entry.add_argument("--out", required=True)
    receive = cmd.add_parser("receive")
    receive.add_argument("path")
    receive.add_argument("--from", dest="sender", required=True)
    receive.add_argument("--kind", choices=sorted(schema.KINDS), required=True)
    history = cmd.add_parser("history")
    history.add_argument("kind", choices=["task", "experiment", "receipt", "finding", "approval",
                                          "revision_approval", "revocation", "package", "review_resource"])
    inventory = cmd.add_parser("compare")
    inventory.add_argument("first")
    inventory.add_argument("second")
    inventory.add_argument("--base")
    inventory.add_argument("--repo", default=".")
    verify = cmd.add_parser("verify")
    verify.add_argument("archive")
    bundle = cmd.add_parser("bundle-check")
    bundle.add_argument("bundle")
    bundle.add_argument("--sha256")
    bundle.add_argument("--repo", default=".")
    revoked = cmd.add_parser("revoke")
    revoked.add_argument("approval")
    expires = cmd.add_parser("review-expiration")
    expires.add_argument("date", help="YYYY-MM-DD or unknown")
    review = cmd.add_parser("review-candidates")
    review.add_argument("--as-of", required=True)
    args = cli.parse_args(argv)
    try:
        kind = args.command
        if kind == "verify":
            value = handoff.verify(args.archive)
        elif kind == "bundle-check":
            value = plan.bundle_check(args.repo, args.bundle, args.sha256)
        elif kind == "compare":
            value = plan.compare(args.repo, args.first, args.second, args.base)
        elif kind == "board":
            board = plan.load_plan()
            value = {**board, **plan.overlaps(board)}
        elif kind == "workspaces":
            value = schema.registry()
        else:
            store = Store(args.db, initialize=kind == "init")
            if kind == "init":
                value = {"database": str(store.path)}
            elif kind == "receive":
                value = {"sha256": store.receive(args.path, args.sender, args.kind)}
            elif kind == "history":
                value = store.history(args.kind)
            elif kind == "review-expiration":
                value = {"event": store.set_expiration(None if args.date == "unknown" else args.date)}
            elif kind == "review-candidates":
                value = store.reviews(date.fromisoformat(schema.iso_date(args.as_of)))
                value["tracked_review_tasks"] = [row for row in plan.load_plan()["tasks"] if row["owner"] == "review"]
            elif kind == "revoke":
                value = {"event": handoff.revoke(store, args.approval)}
            else:
                record = read_record(args.record)
                if kind == "pack":
                    value = package(store, record, args.repo, args.out)
                elif kind == "approve":
                    value = {"approval": handoff.approve(store, record)}
                elif kind == "approve-revision":
                    value = {"approval": handoff.approve_revision(store, record, args.repo)}
                elif kind == "experiment":
                    value = {"event": store.save_experiment(record, args.repo)}
                else:
                    value = {"event": (store.save_task if kind == "task" else store.save_finding)(record)}
        print(json.dumps(value, ensure_ascii=True, indent=2))
    except (OSError, ValueError, TypeError, KeyError, BadZipFile, sqlite3.Error) as error:
        print(f"{args.command}: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
