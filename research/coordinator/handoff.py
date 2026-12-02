"""Versioned handoff packages with content-bound, audience-specific release approval."""

import ast
import csv
from io import BytesIO, StringIO
from pathlib import PurePosixPath
import re
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from . import schema


MAX_FILE = 8 * 1024 * 1024
MAX_TOTAL = 24 * 1024 * 1024
MANIFEST = "handoff.json"
RULES = {
    "development": ("development", schema.READABLE_TYPES),
    "independent-review": ("independent", schema.READABLE_TYPES),
    "blind-evaluation": ("blind", {"protocol", "software", "blind-observations", "instructions"}),
    "external-collaboration": ("external", {"protocol", "blank-observations", "report", "instructions"}),
}
ROLE_PROMPTS = {
    "core": "Implement the specified work and record the exact tested revision, inputs, and remaining dependencies.",
    "lite": "Check collection, firmware, and hardware compatibility. Record measured and synthetic timing separately.",
    "review": "Independently replay the supplied evidence. Return discrepancies with exact file or session references and preserve the original submission.",
    "gemini-original": "Investigate the stated research question independently. Cite primary evidence and distinguish observations from assumptions.",
    "gemini-new": "Develop an independent alternative or check. Report scope, reproducible steps, conflicting evidence, and unresolved questions.",
    "external": "Work only from the approved instructions and deliverables in this package. Return permitted raw exports and enough metadata for replay.",
    "blind-evaluation": "Run the approved blind protocol on the opaque observations. Freeze scores and hashes before any reveal.",
}
NAME = re.compile(r"[a-z0-9][a-z0-9_.-]{0,95}\Z")
BLOCKED = re.compile(r"(^|[\W_])(?:decode[_ -]?key|answer[_ -]?key|expected[_ -]?(?:labels|results|outcomes)|private[_ -]?key|ground[_ -]?truth|classified)([\W_]|$)", re.I)
SECRET = re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----|\b(gh[pousr]_[A-Za-z0-9]{15,}|github_pat_[A-Za-z0-9_]{20,}|sk-[A-Za-z0-9_-]{20,})\b|\b(?:password|api[_ -]?key|access[_ -]?token)\s*[:=]\s*[\w-]{8,}", re.I)
RESTRICTED_KEYS = {"decode", "decode_key", "decoder_key", "decode_map", "key", "answer_key", "ground_truth",
                   "true_class", "true_label", "specimen_label", "expected_label", "expected_labels",
                   "expected_results", "expected_outcomes", "prediction", "predictions", "password",
                   "holdout_seed", "holdout_seeds", "blind_seed", "blind_seeds", "holdout_outcomes",
                   "token", "api_key", "access_token", "private_key", "authorization", "credential"}
BLIND_KEYS = {"class", "label", "labels", "amount_1", "amount_2", "correct_a", "false_a", "outcomes", "seed", "seeds"}


def policy(audience, phase):
    work = schema.workspace(audience)
    schema.require(phase in RULES and RULES[phase][0] == work["role"], "phase and recipient role disagree")
    return RULES[phase][1]


def display_name(name):
    schema.token(name, NAME, "sanitized artifact name")
    schema.require(name != MANIFEST and not BLOCKED.search(name) and ".." not in name and not re.match(
        r"^(?:con|prn|aux|nul|com[1-9]|lpt[1-9])(?:\.|$)", name), "restricted artifact name")
    return name


def check_value(key, value, blind, *, header=False):
    key = key.lower().strip().replace("-", "_").replace(" ", "_")
    schema.require(key not in RESTRICTED_KEYS, f"restricted field {key}")
    if blind and key in BLIND_KEYS and not header:
        schema.require(value is None or value == "" or value == [], f"nonempty blind field {key}")


def inspect_json(document, blind):
    if isinstance(document, dict):
        for key, value in document.items():
            check_value(key, value, blind)
            inspect_json(value, blind)
    elif isinstance(document, list):
        for item in document:
            inspect_json(item, blind)


def inspect_npz(content):
    # The MPIT raw packet permits only a numeric, one-dimensional values array.
    with ZipFile(BytesIO(content)) as archive:
        items = archive.infolist()
        schema.require(len(items) == 1 and items[0].filename == "values.npy"
                       and items[0].file_size <= MAX_FILE, "unsupported or oversized raw packet array")
        raw = archive.read(items[0])
    schema.require(raw.startswith(b"\x93NUMPY") and raw[6:8] == b"\x01\x00", "unsupported raw array format")
    length = int.from_bytes(raw[8:10], "little")
    schema.require(0 < length <= 1024, "invalid raw array header size")
    fields = ast.literal_eval(raw[10:10+length].decode("ascii"))
    schema.fields(fields, ("descr", "fortran_order", "shape"), "raw array header")
    shape = fields["shape"]
    descriptor = re.fullmatch(r"[<>|][iuf]([1248])", fields["descr"])
    schema.require(isinstance(shape, tuple) and len(shape) == 1 and type(shape[0]) is int and shape[0] > 0
                   and descriptor and len(raw)-10-length == shape[0]*int(descriptor[1]),
                   "invalid numeric raw payload")


def inspect_content(name, content, kind, phase):
    display_name(name)
    schema.require(0 < len(content) <= MAX_FILE, "empty or oversized release artifact")
    ext = PurePosixPath(name).suffix
    if ext == ".npz":
        schema.require(name == "raw.npz" and kind in {"blind-observations", "blank-observations"},
                       "only canonical raw.npz may be shared as a binary artifact")
        inspect_npz(content)
        return
    schema.require(ext in {".md", ".txt", ".json", ".csv", ".py"}, "unsupported release format")
    text = content.decode("utf-8-sig")
    schema.require("\0" not in text and not SECRET.search(text), "possible credential or binary content")
    blind = phase == "blind-evaluation"
    if ext == ".json":
        inspect_json(schema.load_json(text), blind)
    if ext == ".csv":
        rows = csv.DictReader(StringIO(text))
        headers = rows.fieldnames or []
        schema.require(headers and len(set(headers)) == len(headers), "invalid CSV fields")
        for header in headers:
            check_value(header, None, blind, header=True)
        for row in rows:
            schema.require(None not in row and None not in row.values(), "invalid CSV row length")
            for key, value in row.items():
                check_value(key, value.strip(), blind)
    if blind:
        schema.require(not re.search(
            r"(?im)^\s*(?:expected (?:results|labels|outcomes)|ground truth|decode key|correct labels|holdout seed)\s*[:=]", text),
            "possible restricted blind content")


def approve(store, record):
    keys = ("sha256", "audience", "phase", "name", "reviewer")
    schema.fields(record, keys, "approval")
    schema.label(record["reviewer"], "local reviewer", 120)
    permitted = policy(record["audience"], record["phase"])
    with store.connect(write=True) as db:
        item = store.object(db, record["sha256"])
        schema.require(item["kind"] in permitted, "artifact classification is restricted for this audience")
        inspect_content(record["name"], item["content"], item["kind"], record["phase"])
        identity = schema.sha256(schema.canonical(record))
        previous = store.latest(db, "approval", identity)
        schema.require(previous is None, "approval was already recorded")
        store.append(db, "approval", identity, record)
    return identity


def revoke(store, approval_id):
    schema.token(approval_id, schema.DIGEST, "approval digest")
    with store.connect(write=True) as db:
        schema.require(any(store.latest(db, kind, approval_id) is not None for kind in ("approval", "revision_approval")),
                       "unknown approval")
        schema.require(store.latest(db, "revocation", approval_id) is None, "already revoked")
        return store.append(db, "revocation", approval_id, {})


def version(value):
    schema.require(type(value) is int and 0 < value <= 999999, "invalid handoff version")


def approve_revision(store, record, repository):
    schema.fields(record, ("commit", "tree", "audience", "phase", "reviewer"), "revision approval")
    policy(record["audience"], record["phase"])
    schema.label(record["reviewer"], "local reviewer", 120)
    actual = schema.git_snapshot(repository, record["commit"])
    schema.require(actual["tree"] == record["tree"], "approved tree does not match Git")
    identity = schema.sha256(schema.canonical(record))
    with store.connect(write=True) as db:
        schema.require(store.latest(db, "revision_approval", identity) is None, "revision approval already recorded")
        store.append(db, "revision_approval", identity, record)
    return identity


def prepare(store, request, repository):
    schema.fields(request, ("task", "experiment", "audience", "phase", "version", "approvals",
                            "revision_approval"), "package request")
    for key in ("task", "experiment"):
        schema.identifier(request[key])
    permitted = policy(request["audience"], request["phase"])
    version(request["version"])
    ids = request["approvals"]
    schema.require(isinstance(ids, list) and 0 < len(ids) <= 32 and len(set(ids)) == len(ids), "invalid approval list")
    documents, packed = [], {}
    with store.connect() as db:
        exp = store.latest(db, "experiment", request["experiment"])
        schema.require(exp is not None and exp["task"] == request["task"], "experiment and task disagree")
        schema.require(schema.git_snapshot(repository, exp["revision"]["commit"]) == exp["revision"],
                       "experiment revision unavailable or tree changed")
        approval_id = schema.token(request["revision_approval"], schema.DIGEST, "revision approval digest")
        approval = store.latest(db, "revision_approval", approval_id)
        required = {**exp["revision"], **{key: request[key] for key in ("audience", "phase")}}
        schema.require(approval is not None and store.latest(db, "revocation", approval_id) is None
                       and all(approval[key] == value for key, value in required.items()),
                       "missing, revoked or incompatible revision approval")
        accounted = set(exp["inputs"]+exp["outputs"])
        total = 0
        for approval_id in ids:
            schema.token(approval_id, schema.DIGEST, "approval digest")
            approved = store.latest(db, "approval", approval_id)
            schema.require(approved is not None and store.latest(db, "revocation", approval_id) is None,
                           "missing or revoked approval")
            schema.require(all(approved[key] == request[key] for key in ("phase", "audience")), "approval scope mismatch")
            schema.require(approved["sha256"] in accounted, "approved object is outside the experiment")
            obj = store.object(db, approved["sha256"])
            name = approved["name"]
            schema.require(obj["kind"] in permitted and name not in packed, "restricted or duplicate artifact")
            inspect_content(name, obj["content"], obj["kind"], request["phase"])
            packed[name] = obj["content"]
            total += len(obj["content"])
            documents.append({"name": name, "kind": obj["kind"], "sha256": obj["digest"],
                              "size": len(obj["content"]), "approval": approval_id})
        schema.require(total <= MAX_TOTAL, "combined artifacts exceed release limit")
        schema.require(len({doc["sha256"] for doc in documents}) == len(documents), "duplicate artifact content")
    manifest = {"schema": schema.HANDOFF, "draft": True, "task": request["task"],
                "experiment": exp["id"], "revision": exp["revision"], "evidence": exp["evidence"],
                "revision_approval": request["revision_approval"],
                "audience": request["audience"], "phase": request["phase"], "version": request["version"],
                "artifacts": sorted(documents, key=lambda row: row["name"])}
    return manifest, packed


def zip_bytes(manifest, packed):
    buffer = BytesIO()
    with ZipFile(buffer, "w") as archive:
        for name, content in [(MANIFEST, schema.canonical(manifest)), *sorted(packed.items())]:
            info = ZipInfo(name)
            info.external_attr = 0o100644 << 16
            archive.writestr(info, content, compress_type=ZIP_DEFLATED)
    return buffer.getvalue()


def verify(archive_path):
    with ZipFile(archive_path) as archive:
        entries = archive.infolist()
        names = [item.filename for item in entries]
        schema.require(2 <= len(entries) <= 33 and len(set(names)) == len(names), "duplicate or excessive ZIP entries")
        schema.require(MANIFEST in names and archive.getinfo(MANIFEST).file_size <= 131072, "ZIP manifest missing or oversized")
        manifest = schema.load_json(archive.read(MANIFEST))
        schema.fields(manifest, ("schema", "draft", "task", "experiment", "revision", "revision_approval", "evidence",
                                "audience", "phase", "version", "artifacts"), "handoff")
        schema.require(manifest["schema"] == schema.HANDOFF and manifest["draft"] is True, "unsupported handoff")
        version(manifest["version"])
        schema.token(manifest["revision_approval"], schema.DIGEST, "revision approval digest")
        permitted = policy(manifest["audience"], manifest["phase"])
        schema.fields(manifest["revision"], ("commit", "tree"), "handoff revision")
        schema.experiment({"id": manifest["experiment"], "task": manifest["task"], "revision": manifest["revision"],
                           "evidence": manifest["evidence"], "inputs": [], "outputs": []})
        items = manifest["artifacts"]
        schema.require(isinstance(items, list) and len(items) == len(entries)-1, "invalid manifest artifacts")
        listed, hashes, approvals, total = set(), set(), set(), 0
        for artifact in items:
            schema.fields(artifact, ("name", "kind", "sha256", "size", "approval"), "artifact")
            name = display_name(artifact["name"])
            approval = schema.token(artifact["approval"], schema.DIGEST, "approval digest")
            digest = schema.token(artifact["sha256"], schema.DIGEST, "artifact digest")
            schema.require(name != MANIFEST and name in names and name not in listed
                           and digest not in hashes and approval not in approvals, "unlisted or duplicate artifact")
            item = archive.getinfo(name)
            size = artifact["size"]
            schema.require(type(size) is int and 0 < size <= MAX_FILE and item.file_size == size
                           and (item.external_attr >> 16 & 0o170000) in (0, 0o100000)
                           and artifact["kind"] in permitted, "unsupported ZIP entry")
            total += size
            schema.require(total <= MAX_TOTAL, "combined artifacts exceed release limit")
            content = archive.read(item)
            schema.require(schema.sha256(content) == digest, "artifact checksum mismatch")
            inspect_content(name, content, artifact["kind"], manifest["phase"])
            listed.add(name)
            hashes.add(digest)
            approvals.add(approval)
        return manifest


def prompt(manifest):
    recipient = manifest["audience"]
    guidance = ROLE_PROMPTS.get(recipient, "Follow the approved instructions and document your independent work.")
    workspace = schema.workspace(recipient)
    lines = [f"# Draft handoff for {workspace['name']}", "", guidance, "",
             f"Task `{manifest['task']}`. Experiment `{manifest['experiment']}`. Version {manifest['version']}.",
             f"Git revision `{manifest['revision']['commit']}`. Evidence **{manifest['evidence']}**.", "",
             "Use the approved files below. Return a separate report with reproduction steps, evidence, and uncertainties.", ""]
    lines.extend(f"- `{artifact['name']}`" for artifact in manifest["artifacts"])
    lines.extend(("", "Draft for user review before sending."))
    return "\n".join(lines) + "\n"
