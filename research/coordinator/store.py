"""Append research and policy events to a local SQLite journal."""

from contextlib import contextmanager
from datetime import date, datetime, timezone
from pathlib import Path
import sqlite3

from . import schema


SCHEMA_VERSION = 1
MAX_RECEIPT = 64 * 1024 * 1024
DDL = """
CREATE TABLE IF NOT EXISTS journal (
    seq INTEGER PRIMARY KEY, kind TEXT NOT NULL, record_id TEXT NOT NULL,
    created_utc TEXT NOT NULL, document BLOB NOT NULL
);
CREATE INDEX IF NOT EXISTS journal_lookup ON journal(kind, record_id, seq DESC);
CREATE TABLE IF NOT EXISTS objects (
    digest TEXT PRIMARY KEY, workspace TEXT NOT NULL, kind TEXT NOT NULL,
    original_name TEXT NOT NULL, content BLOB NOT NULL
);
CREATE TRIGGER IF NOT EXISTS journal_no_update BEFORE UPDATE ON journal
    BEGIN SELECT RAISE(ABORT, 'journal is append-only'); END;
CREATE TRIGGER IF NOT EXISTS journal_no_delete BEFORE DELETE ON journal
    BEGIN SELECT RAISE(ABORT, 'journal is append-only'); END;
CREATE TRIGGER IF NOT EXISTS objects_no_update BEFORE UPDATE ON objects
    BEGIN SELECT RAISE(ABORT, 'originals are immutable'); END;
CREATE TRIGGER IF NOT EXISTS objects_no_delete BEFORE DELETE ON objects
    BEGIN SELECT RAISE(ABORT, 'originals are immutable'); END;
"""


class Store:
    def __init__(self, location, *, initialize=False):
        self.path = Path(location).resolve()
        schema.require(initialize or self.path.is_file(), "initialize the coordinator database first")
        if initialize:
            self.path.parent.mkdir(parents=True, exist_ok=True)
        with self.connect() as db:
            version = db.execute("PRAGMA user_version").fetchone()[0]
            if initialize and version == 0:
                db.executescript(DDL)
                db.execute(f"PRAGMA user_version = {SCHEMA_VERSION}")
            else:
                schema.require(version == SCHEMA_VERSION, "unsupported coordinator database schema")

    @contextmanager
    def connect(self, *, write=False):
        db = sqlite3.connect(self.path, timeout=15)
        db.row_factory = sqlite3.Row
        try:
            if write:
                db.execute("BEGIN IMMEDIATE")
            yield db
            if write:
                db.commit()
        finally:
            db.close()

    def append(self, db, kind, record_id, document):
        when = datetime.now(timezone.utc).isoformat(timespec="seconds")
        return db.execute("INSERT INTO journal(kind,record_id,created_utc,document) VALUES (?,?,?,?)",
                          (kind, record_id, when, schema.canonical(document))).lastrowid

    def entries(self, db, kind):
        rows = db.execute("SELECT seq,record_id,created_utc,document FROM journal WHERE kind=? ORDER BY seq", (kind,))
        return [{"seq": row["seq"], "id": row["record_id"], "at": row["created_utc"],
                 "data": schema.load_json(row["document"])} for row in rows]

    def latest(self, db, kind, record_id):
        row = db.execute("SELECT document FROM journal WHERE kind=? AND record_id=? ORDER BY seq DESC LIMIT 1",
                         (kind, record_id)).fetchone()
        return schema.load_json(row["document"]) if row else None

    def object(self, db, digest):
        schema.token(digest, schema.DIGEST, "object digest")
        row = db.execute("SELECT * FROM objects WHERE digest=?", (digest,)).fetchone()
        schema.require(row is not None, f"unknown object {digest}")
        schema.require(schema.sha256(row["content"]) == digest, "stored bytes failed their digest")
        return row

    def save_task(self, record):
        schema.task(record)
        with self.connect(write=True) as db:
            active = {row["id"]: row["data"] for row in self.entries(db, "task")}
            previous = active.get(record["id"])
            schema.require(previous != record, "duplicate task record")
            active[record["id"]] = record
            todo = list(record["dependencies"])
            visited = set()
            while todo:
                dependency = todo.pop()
                schema.require(dependency in active, f"unknown dependency {dependency}")
                schema.require(dependency != record["id"], "task dependencies would form a cycle")
                if dependency not in visited:
                    visited.add(dependency)
                    todo.extend(active[dependency]["dependencies"])
            seq = self.append(db, "task", record["id"], record)
        return seq

    def save_experiment(self, record, repository):
        schema.experiment(record)
        schema.require(schema.git_snapshot(repository, record["revision"]["commit"]) == record["revision"],
                       "experiment tree does not match Git")
        with self.connect(write=True) as db:
            schema.require(self.latest(db, "task", record["task"]) is not None, "unknown experiment task")
            schema.require(self.latest(db, "experiment", record["id"]) is None, "experiment ID already recorded")
            for digest in set(record["inputs"] + record["outputs"]):
                self.object(db, digest)
            return self.append(db, "experiment", record["id"], record)

    def receive(self, path, sender, kind):
        schema.workspace(sender)
        schema.require(kind in schema.KINDS, "unknown submission type")
        path = Path(path)
        schema.require(path.is_file() and path.stat().st_size <= MAX_RECEIPT, "missing or oversized original")
        with path.open("rb") as source:
            content = source.read(MAX_RECEIPT+1)
        schema.require(0 < len(content) <= MAX_RECEIPT, "empty or oversized original")
        digest = schema.sha256(content)
        with self.connect(write=True) as db:
            prior = db.execute("SELECT 1 FROM objects WHERE digest=?", (digest,)).fetchone()
            schema.require(prior is None, f"duplicate original {digest}")
            db.execute("INSERT INTO objects VALUES (?,?,?,?,?)", (digest, sender, kind, path.name, content))
            self.append(db, "receipt", digest, {"workspace": sender, "kind": kind, "original_name": path.name})
        return digest

    def save_finding(self, record):
        keys = ("id", "type", "experiment", "supports", "text", "supersedes")
        schema.fields(record, keys, "finding")
        for key in ("id", "experiment"):
            schema.identifier(record[key])
        schema.require(record["type"] in schema.FINDINGS, "unknown finding type")
        schema.label(record["text"], "finding text")
        schema.require(isinstance(record["supports"], list) and record["supports"], "finding needs archived evidence")
        schema.require(len(set(record["supports"])) == len(record["supports"]), "duplicate finding evidence")
        with self.connect(write=True) as db:
            schema.require(self.latest(db, "experiment", record["experiment"]) is not None, "unknown finding experiment")
            rows = [row for row in self.entries(db, "finding") if row["id"] == record["id"]]
            previous = rows[-1] if rows else None
            required = previous["seq"] if previous else None
            schema.require(record["supersedes"] == required and (required is None or type(record["supersedes"]) is int),
                           "finding must supersede its current record or start a new ID")
            if previous:
                schema.require(previous["data"]["experiment"] == record["experiment"], "finding experiment changed")
                schema.require(previous["data"]["text"] != record["text"] or
                               previous["data"]["type"] != record["type"], "duplicate finding")
            for digest in record["supports"]:
                self.object(db, digest)
            return self.append(db, "finding", record["id"], record)

    def history(self, kind):
        with self.connect() as db:
            return self.entries(db, kind)

    def set_expiration(self, expires):
        expires = schema.iso_date(expires)
        key = schema.registry()["review_resource"]["id"]
        with self.connect(write=True) as db:
            previous = self.latest(db, "review_resource", key)
            record = {"expires_on": expires}
            schema.require(previous != record, "duplicate review expiration")
            return self.append(db, "review_resource", key, record)

    def reviews(self, today):
        schema.require(isinstance(today, date), "as-of date is required")
        registered = schema.registry()["review_resource"]
        with self.connect() as db:
            latest = self.latest(db, "review_resource", registered["id"])
            activities = self.entries(db, "task")
        expires = (latest or registered)["expires_on"]
        days = (date.fromisoformat(expires) - today).days if expires else None
        current = {entry["id"]: entry["data"] for entry in activities}
        tasks = [{"id": row["id"], "owner": row["owner"], "status": row["status"],
                  "milestones": row["review_milestones"],
                  "blocked_by": [dep for dep in row["dependencies"] if current[dep]["status"] != "complete"]}
                 for row in current.values() if row["status"] != "complete" and row["review_milestones"]]
        return {"as_of": today.isoformat(), "resource": registered["id"], "expires_on": expires,
                "days_remaining": days, "state": ("unknown" if days is None else "expired" if days < 0 else "active"),
                "review_candidates": tasks}
