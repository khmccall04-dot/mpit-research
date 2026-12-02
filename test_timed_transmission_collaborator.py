import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from research.timed_transmission.collaborator import CSV_COLUMNS, check_b2_batches, execute
from research.timed_transmission.intake import WINDOW_COLUMNS, Event, Window, load_packet
from research.timed_transmission.qc import reduce_window
from research.timed_transmission.synthetic import generate


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def save_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows(rows)


class CollaboratorWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.root = Path(temp.name)
        cls.fixture = cls.root / "fixture"
        generate(cls.fixture, "passing")

    def copy_capture(self, name, stages):
        folder = self.root / name
        folder.mkdir()
        source = self.fixture / "calibration"
        shutil.copyfile(source / "manifest.json", folder / "manifest.json")
        windows = [row for row in read_csv(source / "windows.csv") if row["stage"] in stages]
        ids = {row["window_id"] for row in windows}
        save_csv(folder / "windows.csv", WINDOW_COLUMNS, windows)
        with np.load(source / "raw.npz", allow_pickle=False) as source_data:
            raw = source_data["values"]
        events = []
        for row in read_csv(source / "events.csv"):
            if row["window_id"] in ids:
                index = row.pop("raw_index")
                row["raw_value"] = float(raw[int(index)]) if index else ""
                events.append(row)
        save_csv(folder / "events.csv", CSV_COLUMNS, events)
        return folder, events

    def test_csv_command_archives_raw_and_compares_both_references(self):
        folder, _ = self.copy_capture("received", ("dark", "linearity", "blank_check", "blank_verify"))
        windows = read_csv(folder / "windows.csv")
        # The engineering session may include characterization. Offsets preserve the common clock.
        events = read_csv(folder / "events.csv")
        setup = {row["window_id"]: row["stage"] for row in windows if row["stage"] in ("dark", "linearity")}
        offsets = {"dark": 1000., "linearity": 2000.}
        for row in windows:
            if row["window_id"] in setup:
                row["session_id"] = "blank_check-0"
                for field in ("start_s", "end_s"):
                    row[field] = float(row[field]) + offsets[row["stage"]]
        for row in events:
            if row["window_id"] in setup:
                for field in ("start_s", "end_s"):
                    row[field] = float(row[field]) + offsets[setup[row["window_id"]]]
        save_csv(folder / "windows.csv", WINDOW_COLUMNS, windows)
        save_csv(folder / "events.csv", CSV_COLUMNS, events)
        (folder / "device").mkdir()
        (folder / "device" / "readings.txt").write_bytes(b"original instrument data")
        output = self.root / "out-csv"
        ran = subprocess.run([sys.executable, "-m", "research.timed_transmission.collaborator",
                              "--input", str(folder), "--out", str(output)], capture_output=True, text=True, check=False)
        self.assertEqual(ran.returncode, 0, ran.stderr)
        report = json.loads((output / "report.json").read_text(encoding="utf-8"))
        self.assertEqual(report["status"], "ready_for_calibration")
        self.assertEqual(report["evidence"], "synthetic")
        self.assertEqual((folder / "events.csv").read_bytes(), (output / "originals" / "events.csv").read_bytes())
        self.assertEqual((output / "originals" / "device" / "readings.txt").read_bytes(), b"original instrument data")
        self.assertEqual(len(report["reference_pairs"]), 8)
        self.assertTrue(all(row["interpolated_minus_pooled"]["max_abs"] < 1e-12 for row in report["reference_pairs"]))

    def test_partial_bad_timing_and_clipping_keep_records_and_stop_at_right_step(self):
        folder, events = self.copy_capture("partial", ("dark", "linearity", "blank_check"))
        result = execute(folder, self.root / "out-partial")
        self.assertEqual(result["status"], "awaiting_withheld_blanks")
        sample = next(row for row in events if row["event"] == "sample")
        sample["status"] = "clipped"
        save_csv(folder / "events.csv", CSV_COLUMNS, events)
        clipped = self.root / "out-clipped"
        result = execute(folder, clipped)
        self.assertEqual(result["status"], "stopped")
        self.assertEqual(result["last_step"], "blank_qc")
        self.assertEqual(result["read_issues"][0]["reason"], "clipped")
        self.assertTrue(any("clipped" in row["pooled_errors"] for row in read_csv(clipped / "paired-blank-residuals.csv")))
        sample["start_s"] = float(sample["start_s"]) + .3
        save_csv(folder / "events.csv", CSV_COLUMNS, events)
        result = execute(folder, self.root / "out-timing")
        self.assertEqual(result["stops"][0]["code"], "window_timing")
        self.assertEqual(result["last_step"], "timing")

    def test_missing_input_is_reported(self):
        folder = self.root / "missing"
        folder.mkdir()
        result = execute(folder, self.root / "out-missing")
        self.assertEqual(result["last_step"], "schema")
        self.assertEqual(result["stops"][0]["reason"], "missing manifest.json")

    def test_nonlinear_ladder_stops_before_blank_qc(self):
        folder, events = self.copy_capture("nonlinear", ("dark", "linearity", "blank_check"))
        for row in events:
            if row["event"] == "linearity" and row["band"] == "band_1" and row["input_level"] == "1.0":
                row["raw_value"] *= .8
        save_csv(folder / "events.csv", CSV_COLUMNS, events)
        result = execute(folder, self.root / "out-nonlinear")
        self.assertEqual(result["status"], "stopped")
        self.assertEqual(result["last_step"], "detector")
        self.assertIn("ladder", result["stops"][0]["reason"])

    def test_calibration_score_and_threshold_only_use_canonical_packets(self):
        original = self.fixture / "calibration"
        run = self.root / "canonical-lock"
        self.assertEqual(execute(original, run, "calibrate")["status"], "ready_for_blind")
        lock = run / "calibration-lock.json"
        score = execute(self.fixture / "blinded", self.root / "out-blind", "score", lock)
        self.assertEqual(score["status"], "scored_blind")
        self.assertEqual(score["blind_rows"], 24)
        overlap = execute(original, self.root / "overlap", "calibrate", geometry_lock=lock)
        self.assertIn("overlaps", overlap["stops"][0]["reason"])

        fresh = self.root / "fresh"
        shutil.copytree(original, fresh)
        table = read_csv(fresh / "windows.csv")
        for row in table:
            if row["stage"] in ("cutoff", "predict"):
                for key in ("session_id", "preparation_id"):
                    row[key] = "fresh-" + row[key]
        save_csv(fresh / "windows.csv", WINDOW_COLUMNS, table)
        new = self.root / "out-threshold"
        result = execute(fresh, new, "calibrate", geometry_lock=lock)
        self.assertEqual(result["status"], "ready_for_blind", result["stops"])
        self.assertEqual(result["calibration_policy"], "threshold_only")
        old_rules = json.loads(lock.read_text(encoding="utf-8"))["rules"]
        new_rules = json.loads((new / "calibration-lock.json").read_text(encoding="utf-8"))["rules"]
        for arm in old_rules:
            for key in ("directions", "offsets"):
                self.assertEqual(old_rules[arm][key], new_rules[arm][key])
        # This fixture only verifies IDs and code paths. Its copied readings do not simulate fresh preparations.
        packet = load_packet(fresh, "calibration")
        with self.assertRaisesRegex(ValueError, "requires b2-batches.csv"):
            check_b2_batches(packet, fresh)
        batches = {}
        for window in packet.windows:
            if window.stage in ("cutoff", "predict") and window.label == "B2":
                batches[window.preparation] = f"{window.stage}-{int(window.session.rsplit('-', 1)[-1]) % 2}"
        save_csv(fresh / "b2-batches.csv", ("preparation_id", "batch_id"),
                 [{"preparation_id": prep, "batch_id": batch} for prep, batch in batches.items()])
        self.assertEqual(check_b2_batches(packet, fresh)["predict"], ["predict-0", "predict-1"])

    def test_interpolation_corrects_a_hand_calculated_asymmetric_linear_ramp(self):
        band = "band_1"
        # Open rates are 100 at time .25 and 180 at time 4.25. Sample is 140 at time 2.25.
        reads = (Event("open_before", band, 0., .5, .5, 50., "ok", None),
                 Event("sample", band, 1.75, 2.75, 1., 140., "ok", None),
                 Event("open_after", band, 3.5, 5., 1.5, 270., "ok", None))
        window = Window("w", "blank_check", "s", "p", band, 0., 5., "", (), reads)
        rig = {"detector": {"clip_low": -1., "clip_high": 300., "mode": "integrated"}}
        detector = {band: {dwell: {"dark": 0., "raw_min": 1., "raw_max": 280.} for dwell in ("0.5", "1.0", "1.5")}}
        pooled, _ = reduce_window(window, rig, detector)
        corrected, _ = reduce_window(window, rig, detector, interpolate=True)
        self.assertAlmostEqual(pooled[0], np.log(160./140.))
        self.assertAlmostEqual(corrected[0], 0.)


if __name__ == "__main__":
    unittest.main()
