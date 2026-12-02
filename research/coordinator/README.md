# MPIT Research Coordinator

This local coordinator runs on Python 3.11+ and Git with the Python standard library. It works on a separate branch from the experimental tooling. It provides a Git-tracked planning board, an append-only local journal, mechanical checks, and draft handoff packages. Scientific decisions, amendments to acceptance criteria, external messages, and integration remain human actions.

## Get started

```sh
python -m research.coordinator workspaces
python -m research.coordinator board
python -m research.coordinator init
python -m research.coordinator review-candidates --as-of 2026-12-01
```

Edit `registry.json` for the workspace roles and `tasks.json` for public ownership, competing claims, status, and prospective acceptance criteria. Pin those criteria before running a study. The board flags competing claims and potential overlapping submissions by declared scope. It is a triage signal. Confirm actual Git ancestry and file changes before assigning work or proposing integration. [Current submission assessment](ASSESSMENT.md)

The journal tracks local task events, exact experiment snapshots, immutable original receipts, approvals, release attempts, and interpretations. Its default is `runs/coordination/journal.sqlite3`. Use `--db path` before the subcommand to use one shared **local** journal across separate Git worktrees. Commit the board and protocols. Keep the private database out of Git and back it up using a SQLite-aware copy or after closing all coordinator commands. The separate timed transmission command remains the scientific analyzer for those packets.

## Record and check a submission

```sh
python -m research.coordinator receive path/to/original --from gemini-new --kind original
python -m research.coordinator bundle-check path/to/file.bundle --repo path/to/local-clone
python -m research.coordinator compare 8ce2558 e027c5e --base 05cb418 --repo path/to/audit-clone
python -m research.coordinator history receipt
```

Use `--sha256` in `bundle-check` to assert an expected digest. The command verifies the bundle refs and prerequisite objects and leaves the bundle unchanged. The comparison opens local Git objects and checks the claimed base, ancestry, and exact changed paths. Fetch or inspect incoming bundles in a separate audit clone. Unavailable objects produce an explicit result. Run a submitted reproduction command separately, after inspecting its source and deciding whether to execute it. The coordinator never runs a command embedded in a submission.

Register a real task using `task TASK.json` or update it by adding a new task record under the same ID. The task object has `id`, `owner`, `title`, `status`, `dependencies` (other task IDs), and `review_milestones`. Milestones include `pre_run_lock`, `first_measured_packet`, `independent_replication`, `conflicting_finding`, and `before_release`. Register an experiment with `experiment EXPERIMENT.json --repo path/to/checkout`. The object has `id`, `task`, `revision` with complete `commit` and `tree` hashes, `evidence` (synthetic, measured, literature or software), and `inputs` and `outputs` containing received material hashes. Use a commit capturing the actual run's source. The checked-in board has public task assignments. The local journal adds private titles, actual experiment records and artifacts.

Receive independent work with `receive report.md --from review --kind report` and archive it by digest. Use `finding FINDING.json` to add a separate interpretation, conflict, confirmed error, correction, unresolved question, or dependency. The record has `id`, `type`, `experiment`, `supports` (received hashes), `text`, and `supersedes` (null for the first record, otherwise the previous finding sequence number). `history finding` preserves the original and every successor. An operator chooses these categories. The coordinator checks references and records the choice.

## Create a sanitized draft

1. Receive the approved redacted **copy** of each artifact. Keep the submission intact as its own receipt. Use separate classifications for blank observations, blind observations, protocol, instructions, software and reports. Confidential inputs use `expectations`, `decode-key`, `private-evidence`, or `original`. The package allowlist excludes those classifications.
2. Review the contents of each intended export, including labels and hidden expectations in prose and code. Use `approve APPROVAL.json` with `sha256`, `audience`, `phase`, `name` (a vetted flat filename), and `reviewer`. This records the exact content and audience scope. Use `approve-revision REVISION_APPROVAL.json --repo path/to/checkout` with `commit`, `tree`, `audience`, `phase`, and `reviewer`. Check the exact revision itself for any results or other material that must remain withheld.
3. Use `pack REQUEST.json --repo path/to/checkout --out path/to/drafts`. The request has `task`, `experiment`, `audience`, `phase`, positive integer `version`, `approvals` (digests of approvals), and `revision_approval` (digest of the scoped revision approval). Phases are `development`, `independent-review`, `blind-evaluation`, and `external-collaboration`. Each goes to a workspace with the corresponding registered role.
4. Use `verify path/to/handoff.zip`. The ZIP contains the standardized `handoff.json` and the exact approved files. The recipient-specific `prompt.md` is a separate draft generated only from approved packet metadata. Review both before sending manually. `revoke APPROVAL_DIGEST` blocks further packaging under that approval. Existing files remain drafts. Increment the version for a new package.

The journal denies duplicate originals by content hash across names and classifications. Package building validates specific digests, classifications, audience, phase and revision approvals and scans structured fields and common credential patterns. Blind CSV records can carry empty schema label/amount columns. Nonempty values stop the release. Blind packages exclude reports. Numeric MPIT `raw.npz` is accepted after checking the archive structure and array type. General archives and arbitrary binaries can be received and retained but require a vetted, supported export format for handoff. The package limits are 8 MiB per included file and 24 MiB total. Original receipt limit is 64 MiB. `verify` checks bytes and structure, while approval provenance is recorded locally in the journal.

The coordinator is an accident-prevention layer for a trusted operator. Approval is explicit and linked to immutable bytes. Text scanning cannot recognize every semantic encoding of an expected result. Neither local SQLite nor the ZIP authenticates users or protects data from a person with filesystem access. Use OS access controls or another permitted private location for decode keys, true labels and confidential evaluation seeds. Keep blind holdouts in a separate access scope. Review using the smallest approved set of files.

## Review opportunity and future integration

Record the confirmed Business expiration using `review-expiration YYYY-MM-DD`. Report candidates with `review-candidates --as-of YYYY-MM-DD`. The default unknown expiration leaves the opportunity visible without inventing a deadline. Review can prioritize pre-run locks, independent replications, first measured packets, conflicts and release checks. The planning board holds the current blocked requests. A future local dashboard can read the registry and call the journal and package APIs. Authentication, event synchronization across machines, and a GUI are outside the current implementation.
