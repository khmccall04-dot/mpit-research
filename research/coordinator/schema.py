"""Stable record types and validation for the local MPIT coordinator."""

from datetime import date
import hashlib
import json
from pathlib import Path
import re
import subprocess


REGISTRY = Path(__file__).with_name("registry.json")
HANDOFF = "mpit-research-handoff-v1"
READABLE_TYPES = {"protocol", "software", "blank-observations", "blind-observations", "report", "instructions"}
PRIVATE_TYPES = {"expectations", "decode-key", "private-evidence", "original"}
KINDS = READABLE_TYPES | PRIVATE_TYPES
REVISION = re.compile(r"(?:[0-9a-f]{40}|[0-9a-f]{64})\Z")
DIGEST = re.compile(r"[0-9a-f]{64}\Z")
IDENTIFIER = re.compile(r"[a-z][a-z0-9_-]{0,63}\Z")
TASK_STATES = {"queued", "in_progress", "awaiting_dependency", "complete"}
MILESTONES = {"pre_run_lock", "first_measured_packet", "independent_replication", "conflicting_finding", "before_release"}
FINDINGS = {"interpretation", "conflict", "confirmed_error", "unresolved_question", "dependency", "correction"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fields(record, expected, name):
    require(isinstance(record, dict) and record.keys() == set(expected), f"{name} must contain exactly {', '.join(expected)}")


def token(value, regex, name):
    require(isinstance(value, str) and regex.fullmatch(value), f"invalid {name}")
    return value


def identifier(value):
    return token(value, IDENTIFIER, "identifier")


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def canonical(data):
    return (json.dumps(data, allow_nan=False, ensure_ascii=False, sort_keys=True, indent=2) + "\n").encode("utf-8")


def unique_pairs(pairs):
    record = {}
    for key, value in pairs:
        require(key not in record, f"duplicate JSON field {key}")
        record[key] = value
    return record


def load_json(data):
    return json.loads(data, object_pairs_hook=unique_pairs)


def label(value, name, maximum=4096):
    require(isinstance(value, str) and value.strip() and len(value) <= maximum, f"invalid {name}")
    return value


def iso_date(value):
    if value is None:
        return None
    require(isinstance(value, str) and date.fromisoformat(value).isoformat() == value, "date must be YYYY-MM-DD")
    return value


def registry():
    value = load_json(REGISTRY.read_bytes())
    fields(value, ("schema", "workspaces", "review_resource"), "registry")
    require(value["schema"] == "mpit-coordinator-registry-v1", "unsupported registry schema")
    for key, row in value["workspaces"].items():
        identifier(key)
        fields(row, ("role", "name", "owns"), "workspace")
        require(row["role"] in {"development", "independent", "external", "blind"}, "invalid workspace role")
        label(row["name"], "workspace name", 100)
        label(row["owns"], "workspace assignment")
    resource = value["review_resource"]
    fields(resource, ("id", "description", "expires_on"), "review resource")
    identifier(resource["id"])
    label(resource["description"], "review resource")
    iso_date(resource["expires_on"])
    return value


def workspace(workspace_id):
    workspaces = registry()["workspaces"]
    require(workspace_id in workspaces, "unknown workspace")
    return workspaces[workspace_id]


def task(data):
    fields(data, ("id", "owner", "title", "status", "dependencies", "review_milestones"), "task")
    identifier(data["id"])
    workspace(data["owner"])
    label(data["title"], "title", 160)
    require(data["status"] in TASK_STATES, "invalid task state")
    for key, check in (("dependencies", identifier), ("review_milestones", lambda value: require(
            value in MILESTONES, "invalid review milestone"))):
        values = data[key]
        require(isinstance(values, list), f"{key} must be a list")
        for item in values:
            check(item)
        require(len(set(values)) == len(values), f"duplicate {key}")
    require(data["id"] not in data["dependencies"], "a task cannot depend on itself")


def git_snapshot(repo, commit):
    token(commit, REVISION, "full Git commit")
    def git(*args):
        completed = subprocess.run(["git", "-C", str(repo), *args], text=True, capture_output=True, check=False)
        require(completed.returncode == 0, f"Git could not verify {' '.join(args)}")
        return completed.stdout.strip()

    require(git("cat-file", "-t", commit) == "commit", "revision must identify a commit")
    require(git("rev-parse", f"{commit}^{{commit}}") == commit, "commit does not match the exact revision")
    return {"commit": commit, "tree": git("rev-parse", f"{commit}^{{tree}}")}


def experiment(data):
    fields(data, ("id", "task", "revision", "evidence", "inputs", "outputs"), "experiment")
    identifier(data["id"])
    identifier(data["task"])
    fields(data["revision"], ("commit", "tree"), "revision")
    for field_name, value in data["revision"].items():
        token(value, REVISION, f"Git {field_name}")
    require(data["evidence"] in {"synthetic", "measured", "literature", "software"}, "invalid evidence type")
    for kind in ("inputs", "outputs"):
        values = data[kind]
        require(isinstance(values, list), f"{kind} must be a list of archived hashes")
        for value in values:
            token(value, DIGEST, f"{kind} hash")
        require(len(set(values)) == len(values), f"duplicate {kind} hash")
