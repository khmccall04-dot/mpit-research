import unittest

import numpy as np

from research.three_specimen.study import ARMS, SPECIMENS, attenuations, fit_rule, passes, result_record, scores, settings, time_plan


class ThreeSpecimenTests(unittest.TestCase):
    def test_equal_elapsed_matched_specimen_design(self):
        self.assertEqual(SPECIMENS['A'][0], SPECIMENS['B_matches_band_1'][0])
        self.assertEqual(SPECIMENS['A'][1], SPECIMENS['B_matches_band_2'][1])
        for setting in settings():
            for bands in ARMS.values():
                plan = time_plan(setting, bands)
                starts = np.array(plan['starts'])
                row_durations = np.array(plan['integration_per_band'])
                read_time = np.array(plan['reads_per_band']) * setting.frame_time
                np.testing.assert_allclose(np.max(starts + row_durations + read_time, axis=(1, 2)), 60)
                self.assertAlmostEqual(plan['sample_integration'] + plan['flat_integration'] + plan['readout'] +
                                       plan['insert_remove'] + plan['switch'], 60)

    def test_exposure_scaling_and_read_ceiling(self):
        plan = {'integration_per_band': (1, 4, 1)}
        raw = np.array([[[[100, 100], [200, 100], [100, 100]]],
                        [[[100, 100], [200, 110], [100, 100]]]])
        measured, valid = attenuations(raw, plan, 105)
        self.assertAlmostEqual(measured[0, 0], np.log(2))
        np.testing.assert_array_equal(valid, [True, False])

    def test_rule_requires_margin_over_each_control(self):
        rng = np.random.default_rng(23)
        means = np.asarray(tuple(SPECIMENS.values()))
        values = means[:, None] + rng.normal(0, .0003, (4, 200, 2))
        rule = fit_rule(values)
        s = scores(means, rule)
        self.assertGreater(s[0], max(s[1:]))

    def test_failed_negative_readings_cannot_improve_safety_gate(self):
        rows = {name: result_record(np.zeros(1024, bool), np.ones(1024, bool), False) for name in list(SPECIMENS)[1:]}
        rows['A'] = result_record(np.ones(1024, bool), np.ones(1024, bool), True)
        self.assertTrue(passes(rows))
        valid = np.ones(1024, bool)
        valid[:65] = False
        rows['blank'] = result_record(np.zeros(1024, bool), valid, False)
        self.assertEqual(rows['blank']['false_A'], 0)
        self.assertFalse(passes(rows))
