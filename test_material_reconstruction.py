import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np

from material_reconstruction import filtered_backprojection, reconstruct_materials, run_material_reconstruction
from mpit import MU, chord_data
from projection_calibration import run_projection_calibration
from spectral_sweep import compare_bands


class MaterialReconstructionTest(TestCase):
    def setUp(self):
        self.angles = np.linspace(0, 180, 12, endpoint=False)
        self.paths_in_bins = chord_data(self.angles)
        self.pitch = 0.75
        self.attenuation = np.einsum('bm,mda->bda', MU, self.paths_in_bins * self.pitch)
        self.valid = np.ones_like(self.attenuation, dtype=bool)

    def test_calibration_archive_reconstructs_using_independent_coefficients_and_pitch(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            input_path = root / 'raw.npz'
            reference = np.full((2, 1, self.attenuation.shape[1], 1), 1000.0)
            np.savez(input_path, sample=reference * np.exp(-self.attenuation[:, None]),
                     dark=np.zeros_like(reference), open_beam=reference,
                     angles_deg=self.angles, wavelength_nm=[530, 630], saturation_level=[1023, 1023])
            calibration, _ = run_projection_calibration(input_path, root / 'runs')
            material_path = root / 'materials.json'
            materials = {'geometry': 'centered_parallel_beam', 'materials': ['A', 'B'],
                         'wavelength_nm': [530, 630], 'attenuation_per_mm': MU.tolist(),
                         'detector_pitch_mm': self.pitch, 'source': 'synthetic test fixture'}
            material_path.write_text(json.dumps(materials), encoding='utf-8')
            path, report = run_material_reconstruction(calibration / 'calibration.npz', material_path, root / 'runs')
            expected = np.maximum(filtered_backprojection(self.paths_in_bins, self.angles, 64), 0)
            with np.load(path / 'reconstruction.npz', allow_pickle=False) as reconstructed:
                np.testing.assert_allclose(reconstructed['material_maps'], expected, atol=1e-12)
            self.assertEqual(report['rank'], 2)
            self.assertEqual(report['pixel_pitch_mm'], self.pitch)

            material_path.write_text(json.dumps(materials | {'wavelength_nm': [630, 530]}), encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'match the scan bands in order'):
                run_material_reconstruction(calibration / 'calibration.npz', material_path, root / 'runs')

    def test_requires_complete_rays_uniform_half_turn_and_independent_spectra(self):
        invalid = self.valid.copy()
        invalid[0, 0, 0] = False
        with self.assertRaisesRegex(ValueError, 'finite data for every ray'):
            reconstruct_materials(self.attenuation, invalid, self.angles, MU, self.pitch)

        irregular = self.angles.copy()
        irregular[1] += 2
        with self.assertRaisesRegex(ValueError, 'evenly spaced angles'):
            reconstruct_materials(self.attenuation, self.valid, irregular, MU, self.pitch)

        with self.assertRaisesRegex(ValueError, 'rank deficient'):
            reconstruct_materials(self.attenuation, self.valid, self.angles, MU[[0, 0]], self.pitch)

    def test_ridge_matches_an_independent_normal_equation_solution(self):
        strength = 0.1
        penalty = strength * np.linalg.norm(MU, ord=2)
        inverse = np.linalg.solve(MU.T @ MU + penalty**2 * np.eye(2), MU.T)
        paths = np.einsum('mb,bda->mda', inverse, self.attenuation) / self.pitch
        expected = np.maximum(filtered_backprojection(paths, self.angles, 64), 0)
        actual = reconstruct_materials(self.attenuation, self.valid, self.angles, MU, self.pitch,
                                       ridge_strength=strength)
        np.testing.assert_allclose(actual, expected, atol=1e-12)
        with self.assertRaisesRegex(ValueError, 'positive values require two bands'):
            reconstruct_materials(self.attenuation[:1], self.valid[:1], self.angles, MU[:1], self.pitch,
                                  ridge_strength=strength)

    def test_full_single_bands_and_split_dual_band_use_same_total_budget(self):
        split = np.array([250, 251])
        probabilities = np.exp(-self.attenuation)
        allocations = np.stack([split, split.sum() - split])
        counts = np.random.default_rng(11).binomial(allocations[:, :, None, None], probabilities)
        truth = np.zeros((2, 64, 64))
        results = compare_bands(counts, split, self.angles, MU, truth)
        self.assertEqual(results['band_1']['photons_per_ray'], [501])
        self.assertEqual(results['band_2']['photons_per_ray'], [501])
        self.assertEqual(results['two_bands']['photons_per_ray'], [250, 251])
        self.assertTrue(all(arm['rmse'] is not None for arm in results.values()))
