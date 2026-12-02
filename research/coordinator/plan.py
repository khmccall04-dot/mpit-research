"""Git-tracked coordination board and read-only submission comparison."""

from pathlib import Path
from hashlib import file_digest
import re
import subprocess

from . import schema


PLAN = Path(__file__).with_name("tasks.json")


def load_plan(path=PLAN):
    data = schema.load_json(Path(path).read_bytes())
    schema.fields(data, ("schema", "tasks", "availability", "submissions"), "task board")
    schema.require(data["schema"] == "mpit-coordinator-task-board-v1", "unsupported task board")
    schema.require(isinstance(data["availability"], dict) and isinstance(data["tasks"], list)
                   and isinstance(data["submissions"], list), "invalid task board collections")
    workspaces = schema.registry()["workspaces"]
    for key, state in data["availability"].items():
        schema.require(key in workspaces and state in {"active", "blocked", "unknown"}, "invalid availability")
    ids = set()
    for row in data["tasks"]:
        schema.fields(row, ("id", "owner", "claimed_by", "scope", "status", "blocked_by", "acceptance"), "tracked task")
        key = schema.identifier(row["id"])
        schema.require(key not in ids, "duplicate tracked task")
        ids.add(key)
        schema.workspace(row["owner"])
        schema.workspace(row["claimed_by"])
        schema.identifier(row["scope"])
        schema.require(row["status"] in schema.TASK_STATES, "invalid tracked task state")
        schema.label(row["acceptance"], "prospective acceptance criterion")
        schema.require(isinstance(row["blocked_by"], list) and all(isinstance(x, str) and x.strip()
                                                                   for x in row["blocked_by"]), "invalid dependencies")
    ids_by_submission = set()
    for item in data["submissions"]:
        keys = ("id", "workspace", "scope", "category", "reported_tip", "reported_base", "branch",
                "bundle", "sha256", "review", "verification")
        schema.fields(item, keys, "research submission")
        key = schema.identifier(item["id"])
        schema.require(key not in ids_by_submission, "duplicate submission")
        ids_by_submission.add(key)
        schema.workspace(item["workspace"])
        schema.identifier(item["scope"])
        schema.require(item["category"] in {"baseline", "audit-correction", "research-feature", "mixed"},
                       "invalid submission category")
        for field in ("reported_tip", "reported_base"):
            if item[field] is not None:
                schema.require(isinstance(item[field], str) and 7 <= len(item[field]) <= 64
                               and all(c in "0123456789abcdef" for c in item[field]), "invalid reported commit")
        if item["sha256"] is not None:
            schema.token(item["sha256"], schema.DIGEST, "bundle digest")
        schema.require(item["review"] in {"pending", "partial_replay", "independent_replay"}, "invalid review status")
        schema.label(item["verification"], "verification instructions")
    return data


def git(repo, *args):
    return subprocess.run(["git", "-C", str(repo), *args], capture_output=True, check=False)


def resolve(repo, revision):
    schema.require(isinstance(revision, str) and re.fullmatch("[0-9a-f]{7,64}", revision), "provide a commit hash or prefix")
    result = git(repo, "rev-parse", "--verify", "--end-of-options", f"{revision}^{{commit}}")
    if result.returncode:
        return None
    return schema.token(result.stdout.decode().strip(), schema.REVISION, "resolved Git commit")


def bundle_check(repo, path, expected=None):
    path = Path(path).resolve()
    with path.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    schema.require(expected is None or schema.token(expected, schema.DIGEST, "expected digest") == digest,
                   "bundle SHA-256 differs")
    listed = git(repo, "bundle", "list-heads", str(path))
    schema.require(listed.returncode == 0, "invalid or unsupported Git bundle")
    heads = dict((ref, schema.token(commit, schema.REVISION, "bundle head"))
                 for commit, ref in (row.split(maxsplit=1) for row in listed.stdout.decode().splitlines()))
    schema.require(bool(heads), "bundle has no heads")
    verified = git(repo, "bundle", "verify", str(path))
    return {"sha256": digest, "heads": heads, "verified_against_repo": verified.returncode == 0,
            "note": "Original bytes are unchanged. Bundle verification validates refs and prerequisites."}


def paths(repo, older, newer):
    result = git(repo, "diff", "--name-status", "--no-renames", "-z", older, newer)
    schema.require(result.returncode == 0, "Git diff failed")
    items = result.stdout.decode("utf-8", errors="replace").rstrip("\0").split("\0") if result.stdout else []
    return dict(zip(items[1::2], items[::2]))


def compare(repo, first, second, base=None):
    left, right = resolve(repo, first), resolve(repo, second)
    if not (left and right):
        return {"first": left, "second": right, "status": "missing_git_objects"}
    if left == right:
        relation = "same_commit"
    elif git(repo, "merge-base", "--is-ancestor", left, right).returncode == 0:
        relation = "first_is_ancestor"
    elif git(repo, "merge-base", "--is-ancestor", right, left).returncode == 0:
        relation = "second_is_ancestor"
    else:
        relation = "divergent"
    ancestor = resolve(repo, base) if base else None
    if not base:
        common = git(repo, "merge-base", left, right)
        ancestor = common.stdout.decode().strip() if common.returncode == 0 else None
    actual_common = bool(ancestor and all(git(repo, "merge-base", "--is-ancestor", ancestor, sha).returncode == 0
                                          for sha in (left, right)))
    revisions = [schema.git_snapshot(repo, sha) for sha in (left, right)]
    delta = paths(repo, left, right)
    overlap = None
    if actual_common:
        a, b = (paths(repo, ancestor, sha) for sha in (left, right))
        overlap = sorted(a.keys() & b.keys())
    return {"status": relation, "first": revisions[0], "second": revisions[1], "base": ancestor,
            "base_is_common_ancestor": actual_common, "file_differences": delta, "both_changed": overlap}


def overlaps(data):
    by_scope = {}
    for task in data["tasks"]:
        if task["status"] != "complete":
            by_scope.setdefault(task["scope"], []).append(task["claimed_by"])
    submissions = {}
    for row in data["submissions"]:
        if row["category"] != "baseline":
            submissions.setdefault(row["scope"], []).append(row["id"])
    return {"competing_claims": {key: sorted(set(values)) for key, values in by_scope.items()
                                 if len(set(values)) > 1},
            "overlapping_submissions": {key: values for key, values in submissions.items() if len(values) > 1}}
