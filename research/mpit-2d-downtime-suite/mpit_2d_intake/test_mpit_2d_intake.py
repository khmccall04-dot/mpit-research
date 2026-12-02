from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpit_2d_intake as m2d


def _make_clean_packet(seed=101, drift=(1.0, 1.0)):
    rng = np.random.default_rng(seed)
    flat = rng.poisson(8000.0, size=(2, 24, 2)).astype(float)
    samp = rng.poisson(8000.0, size=(2, 24, 60)).astype(float)
    samp[:, 5:19, :] *= 0.72
    samp[0] *= drift[0]
    samp[1] *= drift[1]
    return samp, flat


class TestMpit2DIntake(unittest.TestCase):
    def test_encode_shift_seed_sign_preserved_and_nonnegative(self):
        s_neg = m2d.encode_shift_seed(-1.5)
        s_zero = m2d.encode_shift_seed(0.0)
        s_pos = m2d.encode_shift_seed(+1.5)
        self.assertTrue(all(x >= 0 for x in s_neg + s_zero + s_pos))
        self.assertEqual(len({s_neg, s_zero, s_pos}), 3)
        for enc in (s_neg, s_zero, s_pos):
            np.random.SeedSequence([20261300, *enc])

    def test_clean_packet_passes_qc(self):
        samp, flat = _make_clean_packet()
        res = m2d.validate_sinogram_packet(samp, flat)
        self.assertTrue(res["passed"])
        self.assertEqual(res["issues"], [])

    def test_catches_outer_air_bin_clipping(self):
        samp, flat = _make_clean_packet()
        samp[1, 23, :] *= 0.967  # 3.3% clipping from BG_RADIUS=10.5 at +1.5 shift
        res = m2d.validate_sinogram_packet(samp, flat)
        self.assertFalse(res["passed"])
        self.assertTrue(any("asymmetry" in s for s in res["issues"]))

    def test_catches_saturation_and_nan(self):
        samp, flat = _make_clean_packet()
        samp[0, 10, 5] = 10000.0
        self.assertFalse(m2d.validate_sinogram_packet(samp, flat)["passed"])
        samp2, flat2 = _make_clean_packet()
        samp2[1, 3, 2] = np.nan
        self.assertFalse(m2d.validate_sinogram_packet(samp2, flat2)["passed"])

    def test_pin_shift_recovery_all_five_signed_shifts_under_4pct_drift(self):
        t = np.deg2rad(np.linspace(0.0, 180.0, 60, endpoint=False))
        s = np.arange(24, dtype=float) - 11.5
        for true_shift in (-1.5, -0.5, 0.0, 0.5, 1.5):
            with self.subTest(true_shift=true_shift):
                d0 = s[:, None] - (3.2 * np.cos(t) - (-1.8) * np.sin(t))[None, :]
                d1 = (s[:, None] - true_shift) - (3.2 * np.cos(t) - (-1.8) * np.sin(t))[None, :]
                od0 = 0.25 * 2.0 * np.sqrt(np.maximum(0.0, 1.0 - d0 ** 2))
                od1 = 0.28 * 2.0 * np.sqrt(np.maximum(0.0, 1.0 - d1 ** 2))
                ratio = np.stack([1.04 * np.exp(-od0), 0.96 * np.exp(-od1)], axis=0)
                est = m2d.estimate_pin_shift_m1(ratio)
                self.assertLess(abs(est - true_shift), 0.05)

    def test_air_normalization_cancels_4pct_interband_drift(self):
        samp, flat = _make_clean_packet(drift=(1.04, 0.96))
        res = m2d.validate_sinogram_packet(samp, flat)
        self.assertTrue(res["passed"])
        att = m2d.preprocess_2d_sinogram(res["ratio"], use_air_norm=True, est_shift_bins=0.0)
        self.assertLess(abs(float(att[0, [0, 23], :].mean())), 0.005)
        self.assertLess(abs(float(att[1, [0, 23], :].mean())), 0.005)

    def test_locked_scorer_detects_peak_inside_mask(self):
        rec = np.zeros((24, 24), dtype=float)
        rec[13:16, 14:17] = 0.5
        out = m2d.score_reconstruction_locked(rec, frozen_threshold=0.303)
        self.assertTrue(out["detected"])
        self.assertGreater(out["peak_score"], 0.303)
        out_null = m2d.score_reconstruction_locked(np.zeros((24, 24)), frozen_threshold=0.303)
        self.assertFalse(out_null["detected"])


if __name__ == "__main__":
    unittest.main()
