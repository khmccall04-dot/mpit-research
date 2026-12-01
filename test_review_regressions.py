"""Controls for the independent core review findings."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import mpit
from material_reconstruction import calibration_diagnostics, material_map_metrics, reconstruct_materials
from optical_view_benchmark import predict_views
from spectral_sweep import NEAR_PARALLEL, calibrated_acquisition_arms, draw_partition_counts


class MaterialReviewTests(unittest.TestCase):
    def setUp(self):
        self.angles = np.arange(60) * 3
        self.truth = mpit.phantom()
        self.paths = mpit.chord_data(self.angles)

    def test_signed_map_metrics_and_extreme_conditioning(self):
        attenuation = np.einsum('bm,mda->bda', mpit.MU, self.paths)
        signed = reconstruct_materials(attenuation, np.ones_like(attenuation, bool), self.angles, mpit.MU, 1,
                                       clip_negative=False)
        metrics = material_map_metrics(signed, signed.clip(0), self.truth, nominal=mpit.MU)
        self.assertLess(signed.min(), 0)
        self.assertGreater(sum(metrics['clipped']['total_material']), sum(metrics['signed']['total_material']))
        self.assertEqual(len(metrics['signed']['region_bias']), 2)
        self.assertGreater(metrics['signed']['weak_contrast_fraction'], .8)

        stress = np.array([[.04, .02], [.04, .02000001]])
        perturbed = np.einsum('bm,mda->bda', stress, self.paths)
        perturbed[1] *= 1.001
        adverse = reconstruct_materials(perturbed, np.ones_like(perturbed, bool), self.angles, stress, 1)
        self.assertGreater(adverse.max(), 4000)
        self.assertEqual(calibration_diagnostics(stress, 0)['recovery_status'], 'indeterminate')

    def test_crossing_depends_on_fixed_nominal_labels(self):
        estimated = NEAR_PARALLEL * (1 - .05*np.array([[1, -1], [-1, 1]]))
        info = calibration_diagnostics(estimated, 0, nominal=NEAR_PARALLEL, relative_uncertainty=.05)
        self.assertTrue(info['crosses_nominal_orientation'])
        self.assertEqual(info['recovery_status'], 'indeterminate')
        self.assertFalse(calibration_diagnostics(mpit.MU[::-1], 0,
                                                 nominal=mpit.MU[::-1])['crosses_nominal_orientation'])
        sample = np.einsum('bm,mda->bda', mpit.MU, self.paths)
        valid = np.ones_like(sample, bool)
        first = reconstruct_materials(sample, valid, self.angles, mpit.MU, 1)
        second = reconstruct_materials(sample[::-1], valid[::-1], self.angles, mpit.MU[::-1], 1)
        np.testing.assert_allclose(first, second, atol=1e-12)

    def test_demo_production_precheck_rejects_zero_and_swapped_maps(self):
        with TemporaryDirectory() as directory:
            for maps in (np.zeros_like(self.truth), self.truth[::-1]):
                with self.subTest(maps=maps.sum()), patch('mpit.reconstruct_materials', return_value=maps):
                    with self.assertRaisesRegex(RuntimeError, 'Validation failed'):
                        mpit.run(12, 100, root=directory)
            self.assertEqual(list(Path(directory).iterdir()), [])


class AcquisitionReviewTests(unittest.TestCase):
    def test_counting_model_and_saturation_are_independent(self):
        budgets = np.array([250, 250])
        allocations = np.stack([budgets, 500-budgets])
        transmission = np.ones((2, 64, 60))
        fixed = draw_partition_counts(np.random.default_rng(42), allocations, transmission, 'fixed')
        dual = lambda counts, **kwargs: dict((arm, data) for arm, _, _, data
                                             in calibrated_acquisition_arms(counts, budgets, **kwargs))['two_bands']
        self.assertTrue(dual(fixed)['valid'].all())
        poisson = draw_partition_counts(np.random.default_rng(42), allocations, transmission, 'poisson')
        data = dual(poisson, photon_model='poisson')
        self.assertTrue(data['valid'].all())
        self.assertGreater(np.count_nonzero(data['above_open_beam']), 0)
        self.assertFalse(data['saturated'].any())
        with self.assertRaisesRegex(ValueError, 'exceed the realized incident'):
            dual(poisson)

        poisson[0, 0, 0, :2] = (320, 0)
        data = dual(poisson, photon_model='poisson', saturation_level=320)
        self.assertTrue(data['saturated'][0, 0, 0])
        self.assertTrue(data['zero_signal'][0, 0, 1])
        self.assertFalse(data['valid'][0, 0, :2].any())

    def test_interrupted_demo_has_no_completed_directory(self):
        def interrupt(path, **arrays):
            path.write_bytes(b'interrupted')
            raise OSError('injected interruption')

        with TemporaryDirectory() as directory:
            complete, manifest = mpit.run(12, 100, root=directory)
            with patch('run_archive.np.savez_compressed', side_effect=interrupt):
                with self.assertRaisesRegex(OSError, 'interruption'):
                    mpit.run(12, 100, root=directory)
            self.assertEqual(list(Path(directory).iterdir()), [complete])
            self.assertEqual(manifest['data_sha256'], mpit.file_sha256(complete / 'data.npz'))
            self.assertEqual(set(manifest['module_sha256']), {'mpit.py', 'material_reconstruction.py', 'run_archive.py'})
            with np.load(complete / 'data.npz', allow_pickle=False) as data:
                np.testing.assert_array_equal(data['two_bands_signed_reconstruction'].clip(0),
                                              data['two_bands_reconstruction'])

    def test_cli_rejects_ignored_sweep_photon_override(self):
        path = Path(mpit.__file__)
        result = subprocess.run([sys.executable, '-B', str(path), '--spectral-sweep', '--photons', '100'],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn('supported only by --demo', result.stderr)

    def test_optical_interpolation_uses_training_indices_and_parity(self):
        train = np.array([0, 1, 4, 5])
        holdout = np.array([2, 3])
        angles = np.arange(6) * 30
        training = np.zeros((16, 4))
        training[8] = (0, 10, 4, 14)
        predicted = predict_views(training, train, holdout, angles)
        self.assertEqual(len(predicted), 4)
        np.testing.assert_allclose(predicted['same_parity_interpolation'][8], [2, 12])
        np.testing.assert_allclose(predicted['angle_interpolation'][8], [8, 6])


if __name__ == '__main__':
    unittest.main()
