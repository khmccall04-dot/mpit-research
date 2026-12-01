import unittest

import numpy as np
from scipy.ndimage import shift

from flat_field_benchmark import bounded_plan, paired_summary
from iterative_material_reconstruction import parallel_projector, reconstruct_iterative, reference_precision
from optical_view_benchmark import estimate_parity_shift, predict_aligned_views
from reference_exposure_study import Setting, acquisition_plan, calibrated_readings, flat_weights


class OpticalStudyTests(unittest.TestCase):
    def test_same_exposures_support_both_flat_estimators(self):
        for schedule in ('shared', 'periodic'):
            plan = acquisition_plan(Setting('test', 500, 0), schedule, (0,))
            sample_time = np.array(plan['sample_start']) + plan['sample_duration']/2
            flat_time = np.array(plan['flat_start']) + plan['flat_duration']/2
            sample = ((100 + sample_time)*plan['sample_duration']*.8)[:, None]
            flats = ((100 + flat_time)*plan['flat_duration'])[:, None]
            aligned = calibrated_readings(sample, flats, plan, schedule, estimator='interpolate')
            pooled = calibrated_readings(sample, flats, plan, schedule, estimator='pool')
            np.testing.assert_allclose(aligned['transmission'], .8, rtol=0, atol=1e-13)
            self.assertGreater(np.std(pooled['transmission']), .01)
            np.testing.assert_allclose(flat_weights(plan, 'interpolate').sum(-1), 1)

    def test_cap_charges_each_extra_read_and_uses_single_blank_cycle_per_group(self):
        case = Setting('test', 20000, .08)
        plan = bounded_plan(case, 'shared', (0, 1), 2324, [20000, 20000])
        self.assertGreater(plan['flat_reads'], 1)
        self.assertGreater(plan['sample_reads'], 1)
        self.assertEqual(plan['blank_cycles'], 4)
        self.assertAlmostEqual(plan['sample_frames']*plan['sample_reads']*.02 +
                               plan['flat_frames']*plan['flat_reads']*.02, plan['frame_overhead'])
        self.assertAlmostEqual(sum(plan[key] for key in ('sample_integration', 'flat_integration',
                               'frame_overhead', 'band_switch', 'blank_cycle', 'angle_move')), 60)

    def test_alignment_uses_only_training_and_can_decline(self):
        bins = np.arange(690)
        profile = .1 + np.exp(-((bins-260)/34)**2) + .5*np.exp(-((bins-420)/10)**2)
        angles = np.arange(90)*2
        signal = np.stack([profile if i % 2 == 0 else shift(profile, 13, order=1, mode='nearest')
                           for i in range(90)], axis=1)
        train = np.arange(54)
        holdout = np.array([54, 55])
        diagnostic, output = predict_aligned_views(signal[:, train], train, holdout, angles)
        self.assertAlmostEqual(diagnostic['odd_to_even_bins'], -13, places=5)
        np.testing.assert_allclose(output['angle_interpolation_aligned'][25:665], signal[25:665, holdout], atol=1e-6)
        sparse = np.array([0, 5, 10, 15, 20])
        self.assertIsNone(estimate_parity_shift(signal[:, sparse], sparse, angles)['odd_to_even_bins'])
        modified = signal.copy()
        modified[:, holdout] += 1
        self.assertEqual(estimate_parity_shift(modified[:, train], train, angles), diagnostic)

    def test_reused_flat_precision_matches_dense_inverse_with_a_mask(self):
        sample = np.array([[[50, 60, 70, 80]]])
        flat = np.array([[[90, 110]]])
        valid = np.array([[[True, False, True, True]]])
        weights = np.array([[[1., 0.], [.8, .2], [.4, .6], [0., 1.]]])
        selected = valid[0, 0]
        w = weights[0][selected]
        counts = sample[0, 0, selected]
        ref = flat[0, 0]
        u = w*np.sqrt(ref + 9)/(w @ ref)[:, None]
        cov = np.diag((counts+9)/counts**2) + u @ u.T
        expected = np.linalg.inv(cov)
        expected /= np.diag(expected).mean()
        residual = np.array([[1., 7., -2., .4]])
        actual = reference_precision(sample, flat, valid, weights, 3)(residual)
        np.testing.assert_allclose(actual[0, selected], expected @ residual[0, selected], rtol=1e-13)
        self.assertEqual(actual[0, 1], 0)

    def test_joint_solver_observes_mask_and_exact_discrete_adjoint(self):
        n, views = 16, 20
        projector = parallel_projector(n, np.linspace(0, 180, views, endpoint=False))
        rng = np.random.default_rng(42)
        a, b = rng.normal(size=n*n), rng.normal(size=n*views)
        self.assertAlmostEqual((projector @ a) @ b, a @ (projector.T @ b), places=10)
        matrix = np.array([[.045, .015], [.02, .05]])
        truth = np.zeros((2, n, n))
        truth[0, 5:9, 4:7] = 1
        truth[1, 8:11, 9:12] = 1
        observations = (matrix @ (projector @ truth.reshape(2, -1).T).T).reshape(2, n, views)
        valid = np.ones_like(observations, dtype=bool)
        valid[:, 2, 3] = False
        altered = np.where(valid, observations, np.nan)
        estimated = reconstruct_iterative(altered, valid, matrix, projector, penalty=0, iterations=40)
        unchanged = reconstruct_iterative(observations, valid, matrix, projector, penalty=0, iterations=40)
        np.testing.assert_array_equal(estimated, unchanged)
        self.assertGreaterEqual(estimated.min(), 0)
        self.assertLess(np.sqrt(np.mean((estimated-truth)**2)), .08)

    def test_paired_report_retains_failed_fits_and_partial_seed_blocks(self):
        ok = {'status': 'ok', 'rmse': .1, 'rmse_by_material': [.1, .1], 'region_rmse_by_material': [.2, .3],
              'invalid_rays': 0}
        failure = {'status': 'failed', 'invalid_rays': 2}
        pairs = [{'seed': 4, 'pool': ok, 'interpolate': ok},
                 {'seed': 4, 'pool': ok, 'interpolate': failure}]
        result = paired_summary(pairs, 'pool', 'interpolate')
        self.assertEqual(result['valid_pairs'], 1)
        self.assertEqual(result['complete_seed_blocks'], 0)
        self.assertEqual(result['interpolate']['failed'], 1)
        self.assertIsNone(result['interpolate']['rmse'])
