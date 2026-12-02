#!/usr/bin/env python3
"""Regression tests for the MPIT preparation-variability benchmark and B2 intake analyzer."""

import csv
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

BENCH_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(BENCH_DIR))

import analyze_prep_variability as apv
import ingest_b2_pilot as ibp


class TestPrepVariabilityBenchmark(unittest.TestCase):
    def test_sp260_54_transcriptions_match_printed_tables(self):
        apv.verify_transcriptions()

    def test_summary_json_analog_framing_and_stats(self):
        summary_path = BENCH_DIR / "results" / "prep_variability_summary.json"
        data = json.loads(summary_path.read_text(encoding="utf-8"))

        self.assertIn("analog", data["framing"].lower())
        self.assertIn("r = 0", data["framing"])
        self.assertEqual(data["sp260_54_mode_b_ci95_includes_zero_count"], 3)

        # Verify 3 of 5 Mode B CIs include zero (40, 60, 100 mg/kg)
        sp54 = data["sp260_54_independent_preparations"]
        inc = {k: v["mode_b_mass_normalized"]["corr_r_ci95_includes_zero"] for k, v in sp54.items()}
        self.assertEqual(inc, {
            "nom_20mgkg": False,
            "nom_40mgkg": True,
            "nom_60mgkg": True,
            "nom_80mgkg": False,
            "nom_100mgkg": True,
        })

        # Verify 235 nm single-wavelength repeatability metadata
        t2 = data["sp260_54_within_prep_repeat_scan_table2"]
        self.assertEqual(t2["wavelength_nm"], 235)
        self.assertTrue(t2["single_wavelength_reference"])
        self.assertAlmostEqual(t2["pooled_within_scan_sd_nat"], 0.000297, places=6)

        # Verify SP 260-116 overlapping-difference CI is omitted
        sp116 = data["sp260_116_visible_multisession_table10c"]
        self.assertNotIn("detrended_corr_ci95", sp116)
        self.assertEqual(sp116["n_overlapping_year_diffs"], 18)
        self.assertIn("overlap", sp116["detrended_corr_ci95_note"].lower())


class TestIngestB2Pilot(unittest.TestCase):
    def test_asymmetric_bookend_estimator(self):
        # Asymmetric drift: before=100, after=104, sample=80
        # interpolated (w=0.75): blank = 101 -> -ln(80/101)
        # pooled: blank = 102 -> -ln(80/102)
        a_interp = ibp.compute_a_nat(80.0, 100.0, 104.0, estimator="interpolated", before_weight=0.75)
        a_pool = ibp.compute_a_nat(80.0, 100.0, 104.0, estimator="pooled", before_weight=0.75)
        self.assertAlmostEqual(a_interp, -math.log(80.0 / 101.0), places=10)
        self.assertAlmostEqual(a_pool, -math.log(80.0 / 102.0), places=10)
        self.assertNotAlmostEqual(a_interp, a_pool, places=3)

    def test_end_to_end_csv_and_mode_b_and_check_filter(self):
        rng = np.random.default_rng(12345)
        with tempfile.TemporaryDirectory() as td:
            csv_path = Path(td) / "pilot.csv"
            out_path = Path(td) / "out.json"
            fieldnames = [
                "session_id", "timestamp_utc", "temp_c", "cuvette_id", "specimen_role",
                "prep_id", "load_order", "repeat_id", "mass_or_thick_val", "mass_or_thick_unit",
                "blank_before_g", "sample_g", "blank_after_g",
                "blank_before_r", "sample_r", "blank_after_r", "notes",
            ]
            rows = []
            for s in range(6):
                u_g, u_r = rng.normal(0.0, 0.008), rng.normal(0.0, 0.004)
                # Check filter (1 per session, 2 repeats)
                for r in range(2):
                    ag = 1.11 + u_g + rng.normal(0.0, 0.0002)
                    ar = 1.15 + u_r + rng.normal(0.0, 0.0002)
                    rows.append({
                        "session_id": f"S{s+1:02d}", "timestamp_utc": "2026-12-05T14:00:00Z",
                        "temp_c": "22.5", "cuvette_id": "CHK", "specimen_role": "check_filter",
                        "prep_id": "CHK01", "load_order": "1", "repeat_id": str(r + 1),
                        "mass_or_thick_val": "1.0", "mass_or_thick_unit": "mm",
                        "blank_before_g": "100000", "sample_g": f"{100000 * math.exp(-ag):.2f}", "blank_after_g": "100000",
                        "blank_before_r": "100000", "sample_r": f"{100000 * math.exp(-ar):.2f}", "blank_after_r": "100000",
                        "notes": "",
                    })
                # 3 fresh B2 preps per session, 3 repeats each, with known mass variation
                for p in range(3):
                    mass = 10.0 * (1.0 + rng.normal(0.0, 0.02))
                    scale = mass / 10.0
                    for r in range(3):
                        ag = ibp.CORE_B2_NOMINAL[0] * scale + u_g + rng.normal(0.0, 0.0003)
                        ar = ibp.CORE_B2_NOMINAL[1] * scale + u_r + rng.normal(0.0, 0.0003)
                        rows.append({
                            "session_id": f"S{s+1:02d}", "timestamp_utc": "2026-12-05T14:05:00Z",
                            "temp_c": "22.5", "cuvette_id": f"C{p+1}", "specimen_role": "b2",
                            "prep_id": f"B2_S{s+1}_P{p+1}", "load_order": str(p + 2), "repeat_id": str(r + 1),
                            "mass_or_thick_val": f"{mass:.4f}", "mass_or_thick_unit": "mg/L",
                            "blank_before_g": "100000", "sample_g": f"{100000 * math.exp(-ag):.2f}", "blank_after_g": "100000",
                            "blank_before_r": "100000", "sample_r": f"{100000 * math.exp(-ar):.2f}", "blank_after_r": "100000",
                            "notes": "",
                        })
            with csv_path.open("w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=fieldnames)
                w.writeheader()
                w.writerows(rows)

            subprocess.run(
                [sys.executable, str(BENCH_DIR / "ingest_b2_pilot.py"),
                 "--csv", str(csv_path), "--out", str(out_path),
                 "--estimator", "interpolated", "--before-weight", "0.75", "--n-boot", "100"],
                check=True,
            )
            res = json.loads(out_path.read_text(encoding="utf-8"))
            self.assertEqual(res["mode_a_raw_b2"]["counts"]["sessions"], 6)
            self.assertEqual(res["mode_a_raw_b2"]["counts"]["preps_total"], 18)
            self.assertEqual(res["mode_a_raw_b2"]["counts"]["reads_total"], 54)
            # Mass normalization should sharply reduce between-prep SD
            self.assertLess(
                res["mode_b_mass_normalized_b2"]["sd_prep"]["green"],
                res["mode_a_raw_b2"]["sd_prep"]["green"] * 0.5,
            )
            self.assertEqual(res["check_filter_multisession_anchor"]["n_sessions"], 6)

    def test_self_test_passes(self):
        ibp.run_self_test()


if __name__ == "__main__":
    unittest.main()
