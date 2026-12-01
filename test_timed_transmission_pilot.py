import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from research.timed_transmission.intake import EVENT_COLUMNS, WINDOW_COLUMNS, Event, Window
from research.timed_transmission.pilot import REVIEW, blank_qc, score_blind
from research.timed_transmission.qc import reduce_window


def run_cli(*args):
    return subprocess.run([sys.executable, "-m", "research.timed_transmission", *map(str, args)],
                          capture_output=True, text=True, check=False)


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rows(path):
    with path.open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source))


def write_rows(path, columns, table):
    with path.open("w", newline="", encoding="utf-8") as target:
        writer = csv.DictWriter(target, fieldnames=columns)
        writer.writeheader()
        writer.writerows(table)


class TimedTransmissionPilot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.root = Path(temp.name)
        cls.fixture = cls.root / "passing"
        cls.lock = cls.fixture / "lock.json"
        for args in (("generate", "--scenario", "passing", "--out", cls.fixture),
                     ("lock", "--input", cls.fixture / "calibration", "--out", cls.lock)):
            result = run_cli(*args)
            if result.returncode:
                raise RuntimeError(result.stderr)

    def test_pass_lock_blind_score_and_decode(self):
        record = load(self.lock)
        self.assertEqual(record["review_commit"], REVIEW)
        self.assertEqual(record["status"], "ready_for_blind")
        self.assertEqual(record["evidence"], "synthetic")
        for match in record["equivalence"].values():
            self.assertEqual(match["status"], "equivalent")
            self.assertGreater(match["ci90"][0], -match["repeatability_margin"])
            self.assertLess(match["ci90"][1], match["repeatability_margin"])
        self.assertTrue(record["prediction"]["arms"]["split_50_50"]["clears_gate"])
        self.assertFalse(record["prediction"]["arms"]["band_1"]["clears_gate"])
        self.assertFalse(record["prediction"]["arms"]["band_2"]["clears_gate"])

        output, decoded = self.fixture / "scored.json", self.fixture / "decoded.json"
        scored = run_cli("score", "--input", self.fixture / "blinded", "--lock", self.lock, "--out", output)
        self.assertEqual(scored.returncode, 0, scored.stderr)
        blind = load(output)
        self.assertEqual(blind["lock_sha256"], record["sha256"])
        self.assertEqual(blind["elapsed_s"], 12.8)
        self.assertEqual(len(blind["rows"]), 24)
        self.assertTrue(all("label" not in result and not result["failures"] for result in blind["rows"]))

        revealed = run_cli("decode", "--scores", output, "--lock", self.lock,
                           "--key", self.fixture / "synthetic_decode_key.json", "--out", decoded)
        self.assertEqual(revealed.returncode, 0, revealed.stderr)
        result = load(decoded)
        self.assertEqual(result["score_sha256"], blind["sha256"])
        split = result["outcomes"]["arms"]["split_50_50"]
        self.assertEqual(split["classes"]["A"]["correct_A"], 2)
        self.assertFalse(split["clears_gate"])  # A small feasibility run cannot confirm the Wilson gate.

    def test_fixture_stops_on_withheld_blank_drift_and_score_refuses_it(self):
        self.check_stopped_fixture("excess-drift", "blank_drift")

    def test_fixture_stops_on_failed_equivalence(self):
        self.check_stopped_fixture("failed-equivalence", "single_band_equivalence")

    def check_stopped_fixture(self, scenario, stop_code):
        directory = self.root / scenario
        result = run_cli("generate", "--scenario", scenario, "--out", directory)
        self.assertEqual(result.returncode, 0, result.stderr)
        lock = directory / "lock.json"
        result = run_cli("lock", "--input", directory / "calibration", "--out", lock)
        self.assertEqual(result.returncode, 2, result.stderr)
        stopped = load(lock)
        self.assertEqual(stopped["status"], "stopped")
        self.assertIn(stop_code, [reason["code"] for reason in stopped["stops"]])
        self.assertNotIn("rules", stopped)
        output = directory / "must-not-exist.json"
        result = run_cli("score", "--input", directory / "blinded", "--lock", lock, "--out", output)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertFalse(output.exists())

    def test_initial_nine_blank_windows_can_run_before_any_heldout_or_specimens(self):
        source = self.fixture / "calibration"
        path = self.root / "engineering-only"
        path.mkdir()
        shutil.copyfile(source / "manifest.json", path / "manifest.json")
        windows = [window for window in rows(source / "windows.csv")
                   if window["stage"] in ("dark", "linearity", "blank_check")]
        ids = {window["window_id"] for window in windows}
        events = [event for event in rows(source / "events.csv") if event["window_id"] in ids]
        readings = []
        with np.load(source / "raw.npz", allow_pickle=False) as archive:
            values = archive["values"]
            for event in events:
                if event["raw_index"]:
                    readings.append(values[int(event["raw_index"])])
                    event["raw_index"] = len(readings) - 1
        write_rows(path / "windows.csv", WINDOW_COLUMNS, windows)
        write_rows(path / "events.csv", EVENT_COLUMNS, events)
        np.savez(path / "raw.npz", values=readings)
        result = blank_qc(path)
        self.assertEqual(result["status"], "awaiting_withheld_blanks")
        self.assertEqual(len(result["engineering_blank"]["by_arm"]), 3)
        self.assertNotIn("withheld_blank", result)

    def test_bad_elapsed_ledger_is_rejected_in_blind_workflow(self):
        path = self.clone_blind("unaccounted-time")
        events = rows(path / "events.csv")
        readout = next(event for event in events if event["event"] == "readout")
        readout["start_s"] = float(readout["start_s"]) + .01
        write_rows(path / "events.csv", EVENT_COLUMNS, events)
        with self.assertRaisesRegex(ValueError, "gap, overlap"):
            score_blind(self.lock, path)

    def test_explicit_clipping_and_adc_rail_are_counted_as_failed_blind_reads(self):
        path = self.clone_blind("clipped-data")
        events = rows(path / "events.csv")
        sample = next(event for event in events if event["event"] == "sample")
        with np.load(path / "raw.npz", allow_pickle=False) as archive:
            values = archive["values"]
        index = int(sample["raw_index"])
        values[index] = 10_000_000
        np.savez(path / "raw.npz", values=values)
        for reason in ("detector rail", "clipped"):
            scored = score_blind(self.lock, path)
            result = next(row for row in scored["rows"] if row["window_id"] == sample["window_id"])
            self.assertIsNone(result["score"])
            self.assertFalse(result["calls_A"])
            self.assertIn(reason, result["failures"][0])
            sample["status"] = "clipped"
            write_rows(path / "events.csv", EVENT_COLUMNS, events)

    def test_blind_labels_are_rejected(self):
        path = self.clone_blind("labeled-blind")
        windows = rows(path / "windows.csv")
        windows[0]["label"] = "A"
        write_rows(path / "windows.csv", WINDOW_COLUMNS, windows)
        with self.assertRaisesRegex(ValueError, "unexpected specimen labels"):
            score_blind(self.lock, path)

    def test_tampered_lock_cannot_score(self):
        path = self.root / "tampered-lock.json"
        record = load(self.lock)
        record["rules"]["band_1"]["threshold"] -= 1
        path.write_text(json.dumps(record), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "altered lock"):
            score_blind(path, self.fixture / "blinded")

    def test_exposure_weighting_matches_integrated_and_mean_detectors(self):
        calibration = {"band_1": {str(dwell): {"raw_min": 0., "raw_max": 1000., "dark": 1.}
                                 for dwell in (1., 2., 3.)}}
        for mode in ("integrated", "mean"):
            with self.subTest(mode=mode):
                samples = [(1., 80.), (2., 110.)]
                readings = [("open_before", 3., 100.), ("open_after", 1., 100.)]
                readings.extend(("sample", dwell, rate) for dwell, rate in samples)
                events = tuple(Event(name, "band_1", 0., dwell, dwell,
                                     1+rate*(dwell if mode == "integrated" else 1.), "ok", None)
                               for name, dwell, rate in readings)
                window = Window("w", "blind", "s", "p", "band_1", 0., 7., "", (), events)
                rig = {"detector": {"clip_low": 0, "clip_high": 1000, "mode": mode}}
                value, failures = reduce_window(window, rig, calibration)
                self.assertEqual(failures, [])
                self.assertAlmostEqual(value[0], 0.)

    def clone_blind(self, tag):
        return shutil.copytree(self.fixture / "blinded", self.root / tag)


if __name__ == "__main__":
    unittest.main()
