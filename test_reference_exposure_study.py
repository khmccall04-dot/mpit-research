import unittest

import numpy as np

from reference_exposure_study import (ARMS, CADENCES, TOTAL_TIME, VIEWS, Setting, acquisition_plan,
                                      calibrated_readings, draw_readings, summarize)


class ReferenceExposureTests(unittest.TestCase):
    def test_wall_time_includes_all_cadence_and_spectral_costs(self):
        setting = Setting('test', 2000, 0)
        for cadence, anchors in zip(CADENCES, (2, 5, VIEWS), strict=True):
            for bands in ARMS.values():
                plan = acquisition_plan(setting, cadence, bands)
                self.assertEqual(plan['flat_frames'], anchors * len(bands))
                self.assertEqual(plan['sample_frames'], VIEWS * len(bands))
                self.assertEqual(plan['blank_cycles'], plan['flat_frames'])
                self.assertEqual(plan['band_switches'], 60 if len(bands) == 2 else 0)
                self.assertAlmostEqual(sum(plan[name] for name in (
                    'sample_integration', 'flat_integration', 'frame_overhead',
                    'band_switch', 'blank_cycle', 'angle_move')), TOTAL_TIME)
        shared = acquisition_plan(setting, 'shared', (0,))
        dense = acquisition_plan(setting, 'per_angle', (0, 1))
        self.assertAlmostEqual(shared['time_for_full_sample_integration'], 79.34)
        self.assertAlmostEqual(dense['time_for_full_sample_integration'], 91.8)
        self.assertLess(dense['sample_integration'], shared['sample_integration'])

    def test_exposure_normalization_preserves_truth_and_high_transmission(self):
        setting = Setting('test', 2000, 0)
        transmissions = np.broadcast_to(np.array([[[0.61], [1.02]]]), (1, 2, VIEWS))
        for cadence in CADENCES:
            plan = acquisition_plan(setting, cadence, (0,))
            rate = np.array([[[230.], [450.]]])
            sample = rate*transmissions*plan['sample_duration']
            flat = np.broadcast_to(rate*plan['flat_duration'], (1, 2, len(plan['anchors'])))
            calibrated = calibrated_readings(sample, flat, plan, cadence)
            np.testing.assert_allclose(calibrated['transmission'], transmissions, atol=1e-14)
            self.assertTrue(calibrated['valid'].all())
            self.assertTrue(calibrated['above_open_beam'][0, 1].all())

    def test_periodic_rates_use_sample_timestamps_and_keep_bad_rays(self):
        plan = acquisition_plan(Setting('test', 500, 0), 'periodic', (0, 1))
        sample_mid = np.array(plan['sample_start']) + plan['sample_duration']/2
        flat_mid = np.array(plan['flat_start']) + plan['flat_duration']/2
        sample = ((100 + sample_mid) * plan['sample_duration'] * .75)[:, None]
        flat = ((100 + flat_mid) * plan['flat_duration'])[:, None]
        sample[0, 0, 17] = 0
        calibrated = calibrated_readings(sample, flat, plan, 'periodic')
        self.assertEqual(np.count_nonzero(~calibrated['valid']), 1)
        self.assertTrue(calibrated['zero_signal'][0, 0, 17])
        np.testing.assert_allclose(calibrated['transmission'][calibrated['valid']], .75, atol=1e-14)

    def test_draws_replay_and_failed_trials_have_no_complete_mean(self):
        setting = Setting('test', 500, .08)
        plan = acquisition_plan(setting, 'shared', (0, 1))
        transmission = np.full((2, 4, VIEWS), .5)
        phases = np.array([[0.1, 0.2], [0.3, 0.4]])
        draws = [draw_readings(setting, plan, transmission, phases, np.random.default_rng(32), np.array([500, 500]))
                 for _ in range(2)]
        for left, right in zip(*draws, strict=True):
            np.testing.assert_array_equal(left, right)
        ok = {'status': 'ok', 'rmse': .1, 'rmse_by_material': [.09, .11], 'invalid_rays': 0}
        failed = {'status': 'failed', 'invalid_rays': 3}
        complete = dict.fromkeys(ARMS, ok)
        first = dict.fromkeys(CADENCES, complete)
        second = {**first, 'per_angle': {**complete, 'two_bands': failed}}
        per_angle = summarize([{'results': first}, {'results': second}])['by_cadence']['per_angle']['two_bands']
        self.assertEqual(per_angle['successful'], 1)
        self.assertEqual(per_angle['invalid_rays'], 3)
        self.assertIsNone(per_angle['mean_rmse'])
