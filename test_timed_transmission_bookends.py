import unittest

import numpy as np

from research.timed_transmission.bookends import asymmetric_schedule, interpolate, reduce_both, sample_weight
from research.timed_transmission.stress import BandReads


class TimedBookendTests(unittest.TestCase):
    def test_symmetric_brackets_are_identical_for_arbitrary_detector_counts(self):
        band = BandReads(np.array([[110., 85., 83., 96.], [95., 84., 89., 130.]]),
                         np.array([0., 1.2, 2.2, 3.4]), np.ones(4),
                         np.array([False, True, True, False]), np.zeros(2, dtype=bool))
        a, b = reduce_both({"band_1": [band]}).values()
        np.testing.assert_allclose(sample_weight(band)[2], .5)
        np.testing.assert_allclose(a["band_1"][0], b["band_1"][0], atol=1e-14, rtol=0)

    def test_linear_gain_and_unequal_dwells_preserve_log_attenuation(self):
        dwell = np.array([.5, 1., 1., 1.5])
        start = np.array([0., .8, 1.9, 3.2])
        is_sample = np.array([False, True, True, False])
        rate = 100 + (start + dwell/2)*20
        counts = rate*dwell * np.exp(-.17*is_sample)
        band = BandReads(counts, start, dwell, is_sample, np.array(False))
        self.assertAlmostEqual(interpolate(band), np.average(rate[is_sample], weights=dwell[is_sample]))
        observed = reduce_both({"band_1": [band]})
        self.assertAlmostEqual(observed["interpolated"]["band_1"][0][0], .17)
        self.assertGreater(abs(observed["pooled"]["band_1"][0][0] - .17), .1)

    def test_asymmetric_model_preserves_read_count_sample_integration_and_end(self):
        before = np.array([[0., 1., 0.], [1.15, 1., 1.], [2.30, 1., 0.]])
        settings = {"band_1": {"1.0": {"dark": 2000., "raw_min": 702000., "raw_max": 2402000.}}}
        schedule, detector = asymmetric_schedule({("band_1", 0): {"band_1": before}}, settings)
        after = schedule["band_1", 0]["band_1"]
        np.testing.assert_allclose(after[:, 1], [.5, 1., 1.5])
        self.assertAlmostEqual(after[-1, :2].sum(), before[-1, :2].sum())
        self.assertEqual(detector["band_1"]["0.5"]["raw_max"], 1202000.)
        self.assertEqual(before[0, 1], 1.)


if __name__ == "__main__":
    unittest.main()
