#!/usr/bin/env python3
"""Unit tests for Evidence Library v2 validator tamper-rejection and Lite v1 point screen."""

import copy
import json
import sys
import unittest
from pathlib import Path

LIB_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(LIB_DIR))

import validate_evidence_library as vel
import lite_v1_recipe_transfer as lrt


class TestEvidenceLibraryV2(unittest.TestCase):
    def setUp(self):
        self.base_data = json.loads((LIB_DIR / "evidence_library.json").read_text(encoding="utf-8"))

    def test_valid_library_passes(self):
        res = vel.validate_data(self.base_data)
        self.assertGreaterEqual(res["total_entries"], 16)

    def test_rejects_deleted_required_id(self):
        mut = copy.deepcopy(self.base_data)
        mut["categories"]["path_length_uncertainty"] = [
            e for e in mut["categories"]["path_length_uncertainty"] if e["id"] != "path_precision_quartz_10mm"
        ]
        with self.assertRaises(ValueError):
            vel.validate_data(mut)

    def test_rejects_duplicate_id(self):
        mut = copy.deepcopy(self.base_data)
        dup = copy.deepcopy(mut["categories"]["detector_responsivity_and_noise"][0])
        mut["categories"]["detector_responsivity_and_noise"].append(dup)
        with self.assertRaises(ValueError):
            vel.validate_data(mut)

    def test_rejects_non_null_unsupported_even_when_tier_changed(self):
        for target_id in vel.REQUIRED_UNSUPPORTED_IDS:
            mut = copy.deepcopy(self.base_data)
            found = False
            for cat, entries in mut["categories"].items():
                for e in entries:
                    if e["id"] == target_id:
                        e["value"] = 0.003
                        e["evidence_tier"] = "published_measured_reference"
                        e["quantity_class"] = "measured_distribution"
                        found = True
            self.assertTrue(found, f"{target_id} not found")
            with self.assertRaises(ValueError):
                vel.validate_data(mut)

    def test_sp260_116_glass_series_separated_and_no_iid_ci(self):
        g = None
        for e in self.base_data["categories"]["calibration_and_reference_uncertainty"]:
            if e["id"] == "cal_nist_sp260_116_srm930":
                g = e["value"]
        self.assertIsNotNone(g)
        self.assertAlmostEqual(g["annual_levels_n19"]["sd_a_nat_546p1"], 0.000981, places=6)
        self.assertAlmostEqual(g["raw_year_to_year_changes_n18_overlapping"]["sd_a_nat_546p1"], 0.000894, places=6)
        self.assertAlmostEqual(g["year_to_year_changes_div_sqrt2_n18_overlapping"]["sd_a_nat_546p1"], 0.000632, places=6)
        self.assertAlmostEqual(g["annual_levels_n19"]["descriptive_corr_r"], 0.7301, places=4)
        self.assertAlmostEqual(g["raw_year_to_year_changes_n18_overlapping"]["descriptive_corr_r"], 0.8913, places=4)


class TestLiteV1PointScreen(unittest.TestCase):
    def test_reproduces_adjusted_a_minus_b2_and_pooled_margin(self):
        rows = lrt.compute_transfer_table()
        target = [
            x for x in rows
            if x["recipe"] == "LED-Example Adjusted"
            and x["optics"] == "Lite v1 (WP7113ID)"
            and x["match"] == "R (A-B2)"
        ][0]
        self.assertAlmostEqual(target["resid_a_nat"], -0.000626, places=5)
        self.assertAlmostEqual(target["pooled_margin"], 0.000452, places=5)
        self.assertEqual(target["point_screen_flag"], "EXCEEDS")
        self.assertLess(target["paired_sd_shared_stock"], target["pooled_margin"])
        self.assertGreater(target["paired_sd_indep_stock"], target["pooled_margin"])


if __name__ == "__main__":
    unittest.main()
