from datetime import date
from io import BytesIO
from pathlib import Path
import sqlite3
import subprocess
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from research.coordinator import handoff, plan, schema
from research.coordinator.__main__ import package
from research.coordinator.store import Store


class CoordinatorTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.repo = self.root / "repo"
        self.repo.mkdir()
        self.git("init")
        self.file = self.repo / "check.txt"
        self.commit = self.change("base")
        self.revision = schema.git_snapshot(self.repo, self.commit)
        self.store = Store(self.root / "journal.sqlite3", initialize=True)
        self.task = {"id":"check", "owner":"core", "title":"private task title", "status":"queued",
                     "dependencies":[], "review_milestones":["first_measured_packet"]}
        self.store.save_task(self.task)

    def git(self, *args):
        return subprocess.run(["git", "-C", str(self.repo), "-c", "user.name=Test",
                               "-c", "user.email=test@example.invalid", *args], check=True,
                              capture_output=True, text=True).stdout.strip()

    def change(self, description):
        self.file.write_text(description, encoding="utf-8")
        self.git("add", "check.txt")
        self.git("commit", "-m", description)
        return self.git("rev-parse", "HEAD")

    def receive(self, content, kind, name="source.txt", sender="review"):
        path = self.root / name
        path.write_bytes(content)
        return self.store.receive(path, sender, kind), path

    def experiment(self, hashes):
        return {"id":"run", "task":"check", "revision":self.revision, "evidence":"synthetic",
                "inputs":hashes, "outputs":[]}

    def approval(self, digest, audience="review", phase="independent-review", name="approved.md"):
        return {"sha256":digest, "audience":audience, "phase":phase, "name":name, "reviewer":"operator"}

    def test_revision_is_exact_and_detects_divergent_overlapping_paths(self):
        with self.assertRaisesRegex(ValueError, "full Git"):
            schema.git_snapshot(self.repo, self.commit[:7])
        with self.assertRaisesRegex(ValueError, "does not match"):
            self.store.save_experiment({**self.experiment([]), "revision":{**self.revision, "tree":"f"*40}}, self.repo)
        left = self.change("left")
        self.git("checkout", "--detach", self.commit)
        right = self.change("right")
        comparison = plan.compare(self.repo, left, right, self.commit)
        self.assertEqual(comparison["status"], "divergent")
        self.assertEqual(comparison["both_changed"], ["check.txt"])
        self.assertEqual(comparison["file_differences"], {"check.txt":"M"})
        self.assertEqual(plan.compare(self.repo, "f"*40, right)["status"], "missing_git_objects")

    def test_original_duplicate_preservation_and_append_only_findings(self):
        digest, path = self.receive(b"first report", "report")
        with self.assertRaisesRegex(ValueError, "duplicate original"):
            self.receive(b"first report", "original", name="other.txt")
        path.write_bytes(b"modified")
        with self.store.connect() as db:
            self.assertEqual(self.store.object(db, digest)["content"], b"first report")
            with self.assertRaises(sqlite3.IntegrityError):
                db.execute("UPDATE objects SET content=x'31'")
        self.store.save_experiment(self.experiment([digest]), self.repo)
        original = {"id":"one", "type":"conflict", "experiment":"run", "text":"Reported discrepancy",
                    "supports":[digest], "supersedes":None}
        seq = self.store.save_finding(original)
        with self.assertRaisesRegex(ValueError, "supersede"):
            self.store.save_finding({**original, "text":"Missing link"})
        updated = {**original, "type":"correction", "text":"Rechecked discrepancy", "supersedes":seq}
        self.store.save_finding(updated)
        self.assertEqual([x["data"] for x in self.store.history("finding")], [original, updated])

    def test_blind_isolation_blocks_type_content_wrong_audience_and_revision(self):
        hidden, _ = self.receive(b'{"opaque-1":"A"}', "decode-key")
        mislabeled, _ = self.receive(b"preparation_id,label\nopaque-1,A\n", "blind-observations")
        safe, _ = self.receive(b"preparation_id,label\nopaque-1,\n", "blind-observations")
        creds, _ = self.receive(b'{"access_token":"example"}', "protocol")
        seed, _ = self.receive(b'{"holdout_seed":42}', "protocol")
        self.store.save_experiment(self.experiment([hidden, mislabeled, safe, creds, seed]), self.repo)
        create = lambda digest: self.approval(digest, "blind-evaluation", "blind-evaluation", "input.csv")
        with self.assertRaisesRegex(ValueError, "classification"):
            handoff.approve(self.store, create(hidden))
        with self.assertRaisesRegex(ValueError, "nonempty blind"):
            handoff.approve(self.store, create(mislabeled))
        with self.assertRaisesRegex(ValueError, "restricted field"):
            handoff.approve(self.store, self.approval(creds, name="metadata.json"))
        with self.assertRaisesRegex(ValueError, "restricted field"):
            handoff.approve(self.store, self.approval(seed, name="metadata.json"))
        approval = handoff.approve(self.store, create(safe))
        revision = handoff.approve_revision(self.store, {**self.revision, "audience":"review",
                                                         "phase":"independent-review", "reviewer":"operator"}, self.repo)
        request = {"task":"check", "experiment":"run", "audience":"blind-evaluation", "phase":"blind-evaluation",
                   "version":1, "approvals":[approval], "revision_approval":revision}
        with self.assertRaisesRegex(ValueError, "revision approval"):
            handoff.prepare(self.store, request, self.repo)
        correct = handoff.approve_revision(self.store, {**self.revision, "audience":"blind-evaluation",
                                                       "phase":"blind-evaluation", "reviewer":"operator"}, self.repo)
        handoff.revoke(self.store, approval)
        with self.assertRaisesRegex(ValueError, "revoked approval"):
            handoff.prepare(self.store, {**request, "revision_approval":correct}, self.repo)

    def test_draft_has_exact_allowlist_and_rejects_corruption_and_repeated_version(self):
        digest, _ = self.receive(b"Re-run and check the time ledger.", "instructions", "original-name.txt")
        hidden, _ = self.receive(b"withheld evidence", "private-evidence")
        self.store.save_experiment(self.experiment([digest, hidden]), self.repo)
        approval = handoff.approve(self.store, self.approval(digest, name="instructions.md"))
        rev = handoff.approve_revision(self.store, {**self.revision, "audience":"review",
                                                   "phase":"independent-review", "reviewer":"operator"}, self.repo)
        request = {"task":"check", "experiment":"run", "audience":"review", "phase":"independent-review",
                   "version":1, "approvals":[approval], "revision_approval":rev}
        out = Path(package(self.store, request, self.repo, self.root / "drafts")["draft"])
        manifest = handoff.verify(out / "handoff.zip")
        with ZipFile(out / "handoff.zip") as archive:
            self.assertEqual(set(archive.namelist()), {"handoff.json", "instructions.md"})
            self.assertNotIn(b"withheld evidence", archive.read("handoff.json"))
        self.assertNotIn("private task title", (out / "prompt.md").read_text())
        with self.assertRaisesRegex(ValueError, "checksum"):
            handoff.verify(BytesIO(handoff.zip_bytes(manifest, {"instructions.md":b"x"*manifest["artifacts"][0]["size"]})))
        with self.assertRaisesRegex(ValueError, "already drafted"):
            package(self.store, request, self.repo, self.root / "different")

    def test_board_and_review_expiration(self):
        board = plan.load_plan()
        self.assertEqual(plan.overlaps(board)["competing_claims"]["prep-variability"], ["gemini-new","gemini-original"])
        self.assertEqual(self.store.reviews(date(2026, 12, 2))["state"], "unknown")
        self.store.set_expiration("2026-12-05")
        self.assertEqual(self.store.reviews(date(2026, 12, 2))["days_remaining"], 3)
        self.assertEqual(self.store.reviews(date(2026, 12, 6))["state"], "expired")
        with self.assertRaisesRegex(ValueError, "duplicate task"):
            self.store.save_task(self.task)
        with self.assertRaisesRegex(ValueError, "cannot depend"):
            self.store.save_task({**self.task, "dependencies":["check"]})


if __name__ == "__main__":
    unittest.main()
