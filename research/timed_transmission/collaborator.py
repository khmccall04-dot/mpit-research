"""Receipt, validation and reporting for fixed-path collaborator packets."""

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import shutil
import sys
from zipfile import BadZipFile

import numpy as np

from .intake import (
    ARMS, BLANK_STAGES, EVENT_COLUMNS, PACKET_FILES, READS, file_hash, load_packet, number, read_csv, require,
)
from .pilot import blank_qc, make_lock, score_blind, seal, source_hashes
from .qc import characterization, read_issue, reduce_window, validate_timelines, window_ledger


CAPTURE = "mpit-capture-v1"
BATCH_COLUMNS = ("preparation_id", "batch_id")
CSV_COLUMNS = tuple("raw_value" if key == "raw_index" else key for key in EVENT_COLUMNS)
EXPECTED_ERRORS = (ValueError, TypeError, KeyError, OSError, BadZipFile, csv.Error)


def write_json(path, result):
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def archive_receipt(source, destination, hashes):
    destination.mkdir()
    files = [source / name for name in (*PACKET_FILES, "b2-batches.csv")]
    include = source / "device"
    if include.is_dir():
        require(not include.is_symlink(), "device directory must be local to the packet")
        files.extend(sorted(path for path in include.rglob("*") if path.is_file()))
    for path in files:
        if not path.is_file():
            continue
        require(not path.is_symlink() and path.resolve().is_relative_to(source),
                "packet files must be local to the packet")
        relative = path.relative_to(source)
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
        hashes[relative.as_posix()] = file_hash(target)


def normalize(originals, normalized):
    for filename in PACKET_FILES[:3]:
        require((originals / filename).is_file(), f"missing {filename}")
    manifest = json.loads((originals / "manifest.json").read_text(encoding="utf-8-sig"))
    normalized.mkdir()
    if (originals / "raw.npz").is_file():
        for filename in PACKET_FILES:
            shutil.copyfile(originals / filename, normalized / filename)
        return

    require(manifest.get("capture_version") == CAPTURE or manifest.get("evidence") == "synthetic",
            f"inline measured CSV must declare capture_version {CAPTURE}")
    write_json(normalized / "manifest.json", manifest)
    # Accept the UTF-8 BOM produced by common spreadsheet exports. Preserve the source separately.
    windows = (originals / "windows.csv").read_text(encoding="utf-8-sig")
    (normalized / "windows.csv").write_text(windows, encoding="utf-8")
    values = []
    events = (originals / "events.csv").read_text(encoding="utf-8-sig")
    with (normalized / "events.csv").open("w", newline="", encoding="utf-8") as target:
        writer = csv.DictWriter(target, fieldnames=EVENT_COLUMNS)
        writer.writeheader()
        reader = csv.DictReader(events.splitlines())
        require(tuple(reader.fieldnames or ()) == CSV_COLUMNS, "events.csv: expected " + ",".join(CSV_COLUMNS))
        for line, row in enumerate(reader, 2):
            require(None not in row and None not in row.values(), f"events.csv:{line}: wrong field count")
            value = row.pop("raw_value").strip()
            status = row["status"].strip()
            require(bool(value) == (row["event"].strip() in READS and status in ("ok", "clipped")),
                    f"events.csv:{line}: raw value and read status disagree")
            row["raw_index"] = len(values) if value else ""
            if value:
                try:
                    values.append(number(value))
                except ValueError as error:
                    raise ValueError(f"events.csv:{line}: invalid raw_value") from error
            writer.writerow(row)
    np.savez(normalized / "raw.npz", values=np.asarray(values, dtype=np.float64))


def audit_timing(packet, result):
    errors = []
    ledgers = {}
    for window in packet.windows:
        try:
            ledger = window_ledger(window, packet.rig["policy"])
            ledgers[window.id] = {**ledger, "stage": window.stage, "arm": window.arm,
                                  "reconciliation_error_s": sum(ledger["charged_s"].values()) - ledger["elapsed_s"]}
        except ValueError as error:
            errors.append({"code": "window_timing", "window": window.id, "reason": str(error)})
    result["timing"] = ledgers
    if errors:
        result["stops"].extend(errors)
    else:
        validate_timelines(packet)


def paired_blanks(packet, detector, destination):
    rows = []
    groups = defaultdict(list)
    for window in packet.windows:
        if window.stage not in BLANK_STAGES:
            continue
        pooled, pooled_errors = reduce_window(window, packet.rig, detector)
        linear, linear_errors = reduce_window(window, packet.rig, detector, interpolate=True)
        for index, band in enumerate(ARMS[window.arm]):
            row = {"stage": window.stage, "window": window.id, "session": window.session,
                   "preparation": window.preparation, "arm": window.arm, "band": band,
                   "pooled": None if pooled is None else pooled[index],
                   "interpolated": None if linear is None else linear[index],
                   "pooled_errors": ", ".join(pooled_errors), "interpolated_errors": ", ".join(linear_errors)}
            rows.append(row)
            groups[window.stage, window.arm, band].append(row)
    if not rows:
        return []
    with destination.open("w", newline="", encoding="utf-8") as target:
        writer = csv.DictWriter(target, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    result = []
    for (stage, arm, band), group in sorted(groups.items()):
        complete = [row for row in group if row["pooled"] is not None and row["interpolated"] is not None]
        a = np.array([row["pooled"] for row in complete])
        b = np.array([row["interpolated"] for row in complete])
        summaries = {}
        for name, values in (("pooled", a), ("interpolated", b), ("interpolated_minus_pooled", b-a)):
            summaries[name] = {"mean": float(values.mean()), "rms": float(np.sqrt(np.mean(values**2))),
                               "max_abs": float(np.max(np.abs(values)))} if len(values) else None
        result.append({"stage": stage, "arm": arm, "band": band, "windows": len(group),
                       "pairs": len(complete), "omitted_pairs": len(group)-len(complete), **summaries})
    return result


def measured_policy(packet):
    policy = packet.rig["policy"]
    require(policy.get("budget_basis") == "measured_overhead",
            "measured packets must document an elapsed budget based on measured overhead")
    require(isinstance(policy.get("budget_note"), str) and policy["budget_note"].strip(),
            "measured packet needs a budget note with observed overhead and chosen window")


def check_b2_batches(packet, original):
    path = original / "b2-batches.csv"
    require(path.is_file(), "measured threshold-only calibration requires b2-batches.csv")
    batches = {}
    for row in read_csv(path, BATCH_COLUMNS):
        prep, batch = (row[key] for key in BATCH_COLUMNS)
        require(prep and batch and prep not in batches, "missing or duplicate B2 preparation batch")
        batches[prep] = batch
    stages = {}
    for stage in ("cutoff", "predict"):
        ids = {w.preparation for w in packet.stage(stage) if w.label == "B2"}
        require(ids and ids <= batches.keys(), f"{stage}: missing B2 preparation batch mapping")
        stages[stage] = sorted({batches[prep] for prep in ids})
        require(len(stages[stage]) >= 2, f"{stage}: need at least two B2 batches")
    require(not set(stages["cutoff"]).intersection(stages["predict"]),
            "threshold-only prediction must use separate B2 batches from cutoff calibration")
    return stages


def execute(source, output, phase="blank", lock_path=None, geometry_lock=None):
    source, output = Path(source).resolve(), Path(output).resolve()
    require(not output.is_relative_to(source), "output must be outside the received packet")
    output.mkdir(parents=True, exist_ok=False)
    result = {"workflow": CAPTURE, "requested_phase": phase, "status": "stopped", "evidence": "unverified",
              "receipt_sha256": {}, "stops": [],
              "implementation_sha256": {**source_hashes(), Path(__file__).name: file_hash(__file__)}}
    step = "receipt"
    try:
        require(source.is_dir(), "received packet directory does not exist")
        archive_receipt(source, output / "originals", result["receipt_sha256"])
        step = "schema"
        normalized = output / "packet"
        normalize(output / "originals", normalized)
        packet = load_packet(normalized, "blind" if phase == "score" else "calibration")
        result["evidence"] = packet.manifest["evidence"]
        result["normalized_sha256"] = packet.hashes
        result["elapsed_budget_s"] = number(packet.rig["policy"]["elapsed_s"])
        result["rig_summary"] = {key: packet.rig[key] for key in ("bands", "detector", "policy")}
        result["window_counts"] = dict(Counter(w.stage for w in packet.windows))
        reads = [(w, event, read_issue(event, packet.rig["detector"])) for w in packet.windows
                 for event in w.events if event.name in READS]
        result["read_issues"] = [{"window": w.id, "event": event.name, "band": event.band, "start_s": event.start,
                                  "reason": issue} for w, event, issue in reads if issue]
        step = "timing"
        audit_timing(packet, result)
        if result["stops"]:
            return result
        if packet.manifest["evidence"] == "measured":
            measured_policy(packet)
        if phase == "score":
            step = "blind_scoring"
            scores = score_blind(lock_path, normalized)
            write_json(output / "blind-scores.json", scores)
            result.update(status=scores["status"], blind_rows=len(scores["rows"]),
                          blind_failed=sum(bool(row["failures"]) for row in scores["rows"]),
                          score_sha256=scores["sha256"])
            return result
        step = "detector"
        detector = characterization(packet)
        result["detector_characterization"] = detector
        step = "blank_qc"
        result["reference_pairs"] = paired_blanks(packet, detector, output / "paired-blank-residuals.csv")
        qc = blank_qc(normalized)
        write_json(output / "blank-qc.json", qc)
        result["stops"].extend(qc["stops"])
        result["status"] = qc["status"]
        if phase == "calibrate" and qc["status"] == "ready_for_calibration":
            step = "calibration_lock"
            result["status"] = "stopped"
            if packet.manifest["evidence"] == "measured" and geometry_lock is not None:
                result["B2_batches"] = check_b2_batches(packet, output / "originals")
            lock = make_lock(normalized, geometry_lock=geometry_lock)
            write_json(output / "calibration-lock.json", lock)
            result["stops"].extend(lock["stops"])
            result.update(status=lock["status"], lock_sha256=lock["sha256"],
                          calibration_policy=lock.get("calibration_policy", "full_fit"),
                          calibration_prediction=lock.get("prediction"))
        return result
    except EXPECTED_ERRORS as error:
        result["status"] = "stopped"
        result["stops"].append({"code": step, "reason": str(error)})
        return result
    finally:
        result["last_step"] = step
        write_json(output / "report.json", seal(result))
        (output / "report.md").write_text(markdown_report(result), encoding="utf-8")


def markdown_report(result):
    status = result["status"]
    lines = ["# MPIT fixed-path transmission packet report", "", f"Evidence **{result['evidence']}**.",
             f"Packet status **{status}**. Last step **{result['last_step']}**."]
    if "elapsed_budget_s" in result:
        lines.append(f"Declared arm budget {result['elapsed_budget_s']:g} seconds.")
        rig = result["rig_summary"]
        bands = ", ".join(f"{band['id']} ({band['center_nm']} nm)" for band in rig["bands"].values())
        detector = rig["detector"]
        lines.append(f"Bands {bands}. Fixed gain {detector['gain']}, readings in {detector['raw_unit']}.")
    if result["stops"]:
        lines.extend(("", "## Stops", ""))
        for stop in result["stops"]:
            details = stop.get("reason", "")
            if "observed" in stop:
                details = f"observed {stop['observed']} with limit {stop['limit']}"
            lines.append(f"- {stop['code']} {stop.get('window', '')} — {details}")
    if "read_issues" in result:
        counts = Counter(issue["reason"] for issue in result["read_issues"])
        lines.append("Recorded read issues " + (", ".join(f"{count} {name}" for name, count in counts.items()) or "0") + ".")
    if "timing" in result:
        lines.extend(("", "## Elapsed time and charged events", "",
                      f"{len(result['timing'])} windows reconciled. The machine report retains the duration of each event type per window."))
        stages = defaultdict(list)
        for ledger in result["timing"].values():
            if ledger["stage"] not in ("dark", "linearity"):
                stages[tuple(ledger["band_order"])].append(ledger)
        for bands, group in stages.items():
            overhead = [sum(ledger["charged_s"].get(key, 0.) for key in ("readout", "insert", "remove", "switch", "settle"))
                        for ledger in group]
            elapsed = [ledger["elapsed_s"] for ledger in group]
            residual = max(abs(ledger["reconciliation_error_s"]) for ledger in group)
            lines.append(f"- {' → '.join(bands)}. Elapsed {min(elapsed):.4g}–{max(elapsed):.4g} s. "
                         f"Readout, handling, switching and settling {min(overhead):.4g}–{max(overhead):.4g} s. "
                         f"Largest reconciliation error {residual:.3g} s.")
    if "detector_characterization" in result:
        lines.extend(("", "## Detector", "", "| Band | Dwell (s) | Dark mean (SD) | Ladder max relative error | Native linear range |",
                      "| --- | ---: | ---: | ---: | ---: |"))
        for band, dwells in result["detector_characterization"].items():
            for dwell, row in dwells.items():
                lines.append(f"| {band} | {dwell} | {row['dark']:.5g} ({row['dark_sd']:.4g}) | "
                             f"{row['max_rel_error']:.2%} | {row['raw_min']:.6g} to {row['raw_max']:.6g} |")
    if result.get("reference_pairs"):
        lines.extend(("", "## Paired blank residuals", "",
                      "| Stage | Arm | Band | Valid pairs | Pooled RMS | Interpolated RMS | Pooled / interpolated max abs |",
                      "| --- | --- | --- | ---: | ---: | ---: | ---: |"))
        for row in result["reference_pairs"]:
            a, b = row["pooled"], row["interpolated"]
            metrics = f"{a['rms']:.5g} | {b['rms']:.5g} | {a['max_abs']:.5g} / {b['max_abs']:.5g}" if a else "— | — | —"
            lines.append(f"| {row['stage']} | {row['arm']} | {row['band']} | {row['pairs']}/{row['windows']} | {metrics} |")
        lines.extend(("", "Residuals are natural-log attenuation on identical readings. "
                      "The existing pooled stop rule determines the status. The paired CSV retains every blank window and its failures."))
    if status == "awaiting_withheld_blanks":
        lines.extend(("", "Next measurement is at least three fresh handled blanks in a separate session, "
                      "each in both single-band arms and the split with both split orders represented."))
    if status == "ready_for_calibration":
        lines.extend(("", "The blank packet supports calibration planning. Classifier transfer requires independent A, B1, B2 "
                      "and blank sessions under the recorded instrument settings."))
    if status == "scored_blind":
        lines.extend(("", f"Blind windows {result['blind_rows']}, failed windows {result['blind_failed']}. "
                      "Record the score hash before decoding labels."))
    if status == "ready_for_blind":
        lines.extend(("", f"Calibration policy **{result['calibration_policy']}**. "
                      "Record the calibration lock hash and preserve a separate blind cohort before scoring."))
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="received packet directory")
    parser.add_argument("--out", required=True, help="new local analysis directory")
    parser.add_argument("--phase", choices=("blank", "calibrate", "score"), default="blank")
    parser.add_argument("--lock", help="passing calibration lock for --phase score")
    parser.add_argument("--geometry-lock", help="passing geometry source for threshold-only --phase calibrate")
    args = parser.parse_args()
    if (args.phase == "score") != bool(args.lock) or (args.geometry_lock and args.phase != "calibrate"):
        parser.error("--lock belongs to score; --geometry-lock belongs to calibrate")
    try:
        result = execute(args.input, args.out, args.phase, args.lock, args.geometry_lock)
    except EXPECTED_ERRORS as error:
        print(str(error), file=sys.stderr)
        return 2
    print(f"{result['status']}: {Path(args.out) / 'report.md'}")
    return 2 if result["status"] in ("stopped", "awaiting_withheld_blanks") else 0


if __name__ == "__main__":
    raise SystemExit(main())
