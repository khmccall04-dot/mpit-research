from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from projection_calibration import calibrate_projections, run_projection_calibration


class ProjectionCalibrationTest(TestCase):
    def test_recovers_transmission_and_preserves_out_of_range_measurements(self):
        sample = np.array([[[[30, 61]], [[34, 63]]], [[[26, 59]], [[30, 61]]]])
        dark = np.array([[[[10]], [[14]]], [[[7]], [[9]]]])
        open_beam = np.array([[[[52, 52]]], [[[48, 88]]]])
        result = calibrate_projections(sample, dark, open_beam, [100, 100])
        expected = [[[0.5, 1.25]], [[0.5, 0.65]]]
        np.testing.assert_allclose(result['transmission'], expected)
        np.testing.assert_allclose(result['attenuation'], -np.log(expected))
        self.assertTrue(result['valid'].all())
        self.assertTrue(result['above_open_beam'][0, 0, 1])

    def test_marks_saturation_and_invalid_references_without_clipping(self):
        sample = np.array([[[[52, 150, 102], [20, 9, np.nan]]]])
        dark = np.array([[[[2], [10]]]])
        open_beam = np.array([[[[102, 102, 102], [10, 110, 110]]]])
        result = calibrate_projections(sample, dark, open_beam, [150])
        np.testing.assert_array_equal(result['valid'], [[[True, False, True], [False, False, False]]])
        self.assertTrue(result['saturated'][0, 0, 1])
        self.assertTrue(result['bad_reference'][0, 1, 0])
        self.assertTrue(result['bad_sample'][0, 1, 1:].all())
        self.assertTrue(np.isnan(result['attenuation'][~result['valid']]).all())

    def test_checks_paired_angles_and_archives_arrays_with_provenance(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            input_path = root / 'scan.npz'
            data = {
                'sample': np.full((2, 2, 2, 3), 52),
                'dark': np.full((2, 1, 2, 1), 2),
                'open_beam': np.full((2, 1, 2, 1), 102),
                'angles_deg': [0, 90, 180],
                'wavelength_nm': [530, 630],
                'saturation_level': [255, 255],
            }
            np.savez(input_path, **data)
            original = input_path.read_bytes()
            path, report = run_projection_calibration(input_path, root / 'runs')
            self.assertEqual(input_path.read_bytes(), original)
            self.assertEqual(report['input_sha256'], sha256(original).hexdigest())
            self.assertEqual(json.loads((path / 'manifest.json').read_text()), report)
            self.assertEqual(report['mask_counts_per_band']['valid'], [6, 6])
            arrays_path = path / 'calibration.npz'
            self.assertEqual(report['calibration_data_sha256'], sha256(arrays_path.read_bytes()).hexdigest())
            with np.load(arrays_path, allow_pickle=False) as calibrated:
                np.testing.assert_allclose(calibrated['attenuation'], np.log(2))
                np.testing.assert_array_equal(calibrated['angles_deg'], data['angles_deg'])
                np.testing.assert_array_equal(calibrated['wavelength_nm'], data['wavelength_nm'])

            np.savez(input_path, **(data | {'angles_deg': [0, 90, 90]}))
            with self.assertRaisesRegex(ValueError, 'distinct finite angles'):
                run_projection_calibration(input_path, root / 'runs')
            self.assertEqual(list(path.parent.iterdir()), [path])
