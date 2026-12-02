import unittest

import numpy as np

from research.timed_transmission.b2_recalibration import (
    ROOT, attenuation, diagnostic_frontier, load_json, make_cohort, rerank, session_events, summarize,
)
from research.timed_transmission.stress import NOMINAL


class B2RecalibrationTest(unittest.TestCase):
    protocol = load_json(ROOT / "B2_PROTOCOL.json")

    def test_covariance_models_preserve_first_band_and_blank(self):
        cohort = make_cohort(self.protocol, 40131, 20000, len(NOMINAL), 2)
        observations = [attenuation(self.protocol, cohort, model, .015) for model in self.protocol["models"]]
        for value in observations:
            np.testing.assert_array_equal(value[:, 3], 0.)
        for index, expected in enumerate((0., .9, 1.)):
            np.testing.assert_allclose(observations[index][..., 0], observations[0][..., 0], atol=1e-15)
            actual = np.corrcoef(observations[index][:, 2].reshape(-1, 2), rowvar=False)[0, 1]
            self.assertAlmostEqual(actual, expected, delta=.025)
        shared = observations[-1][:, 2].reshape(-1, 2)
        np.testing.assert_allclose(shared[:, 0]/NOMINAL[2, 0], shared[:, 1]/NOMINAL[2, 1], atol=1e-14)
        self.assertAlmostEqual(shared[:, 0].std(), .015, delta=.0005)

    def test_threshold_keeps_frozen_geometry_and_uses_strict_cutoff_rank(self):
        rule = {"directions": [[1.]], "offsets": [0.], "threshold": .3}
        cutoff = np.zeros((768, 4, 1, 1))
        cutoff[:, 1, 0, 0] = np.arange(768)
        cutoff[:, 2, 0, 0] = np.arange(768)+1
        refreshed = rerank(rule, cutoff, 762)
        self.assertEqual(rule["threshold"], .3)
        self.assertEqual(refreshed["threshold"], 762)
        self.assertEqual(refreshed["directions"], rule["directions"])
        self.assertEqual(refreshed["offsets"], rule["offsets"])

    def test_session_endpoints_count_invalid_controls_as_adverse(self):
        calls = np.zeros((2, 4, 2), dtype=bool)
        invalid = np.zeros_like(calls)
        calls[0, 0] = True
        calls[1, 0, 0] = True
        invalid[1, 0, 1] = True
        invalid[0, 2, 0] = True
        calls[1, 2, 1] = True
        events = session_events(calls, invalid)
        self.assertEqual(events[:, 0].tolist(), [True, False])
        self.assertEqual(events[:, 2].tolist(), [True, True])
        stats = summarize(self.protocol, calls, invalid, events)
        self.assertEqual(stats["B2"]["calls_A"], 1)
        self.assertEqual(stats["B2"]["invalid"], 1)
        self.assertEqual(stats["B2"]["adverse_or_detected_sessions"], 2)

    def test_held_out_frontier_detects_separability_with_a_bad_locked_cutoff(self):
        readings = np.zeros((100, 4, 2, 1))
        readings[:, 0] = 3.
        readings[:, 2] = 1.
        rule = {"directions": [[1.]], "offsets": [0.], "threshold": .5}
        result = diagnostic_frontier((readings, np.zeros(readings.shape[:-1], dtype=bool)), rule, self.protocol)
        self.assertEqual(result["cutoff_with_max_A_and_control_gates"], 1.)
        self.assertGreater(result["highest_A_lower95_with_control_gates"], .8)
        self.assertLess(result["lowest_B2_upper95_with_A_gate"], .05)


if __name__ == "__main__":
    unittest.main()
