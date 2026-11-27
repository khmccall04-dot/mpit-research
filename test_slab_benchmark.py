import json
import math
from hashlib import sha256
from tempfile import TemporaryDirectory
from unittest import TestCase

from slab_benchmark import DATASET_PATH, run_glass_benchmark


class SlabBenchmarkTest(TestCase):
    def test_report_uses_published_endpoints_and_held_out_midpoint(self):
        with TemporaryDirectory() as runs:
            path, report = run_glass_benchmark(runs)
            self.assertEqual(json.loads(path.read_text(encoding='utf-8')), report)

        expected = math.sqrt(32.915 * 11.606)
        result = report['held_out']
        self.assertEqual(report['fit']['incidence_deg'], 0)
        self.assertEqual([point['nominal_thickness_mm'] for point in report['fit']['points']], [1.0, 2.0])
        self.assertEqual(result['nominal_thickness_mm'], 1.5)
        self.assertEqual(result['measured_transmittance_percent'], 19.838)
        self.assertAlmostEqual(result['predicted_transmittance_percent'], expected, places=12)
        self.assertAlmostEqual(result['measured_minus_predicted_percentage_points'], 19.838 - expected, places=12)
        self.assertEqual(report['dataset_sha256'], sha256(DATASET_PATH.read_bytes()).hexdigest())
        self.assertEqual(len(report['dataset']['measurements']), 4)
        self.assertEqual(report['assessment']['status'], 'exploratory')
        self.assertIsNone(report['assessment']['passed'])

    def test_rerun_preserves_previous_report(self):
        with TemporaryDirectory() as runs:
            first_path, first_report = run_glass_benchmark(runs)
            second_path, second_report = run_glass_benchmark(runs)
            self.assertNotEqual(first_path, second_path)
            self.assertEqual(json.loads(first_path.read_text(encoding='utf-8')), first_report)
            self.assertEqual(first_report['held_out'], second_report['held_out'])
