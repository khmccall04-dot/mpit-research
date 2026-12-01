from types import SimpleNamespace
import unittest

import numpy as np

from research.timed_transmission.intake import ARMS, CLASSES
from research.timed_transmission.pilot import BOOTSTRAP_DRAWS, BOOTSTRAP_SEED, outcome_summary, score_row
from research.timed_transmission.stress import gain_average, outcome, qc_result


class TimedTransmissionStressTests(unittest.TestCase):
    def test_gain_integration_matches_fine_midpoint_integration(self):
        start = np.array([0., 1., 2.1])
        dwell = np.array([.1, 1., 1.7])
        phase, amplitude, period = 1.6, .06, 12.
        offsets = (np.arange(20000)+.5)/20000
        grid = start[:, None] + dwell[:, None]*offsets
        expected = np.exp(amplitude*np.sin(phase + 2*np.pi*grid/period)).mean(axis=1)
        np.testing.assert_allclose(gain_average(phase, start, dwell, amplitude, period), expected, atol=2e-7, rtol=0)

    def test_fast_outcome_matches_the_pilot_scorer_including_failed_reads(self):
        rng = np.random.default_rng(3402)
        sessions, replicates = 5, 2
        draws = np.random.default_rng(BOOTSTRAP_SEED).integers(sessions, size=(BOOTSTRAP_DRAWS, sessions))
        rules, observations = {}, {}
        for arm, bands in ARMS.items():
            rules[arm] = {"directions": [[1.] * len(bands)], "offsets": [0.], "threshold": .02}
            values = rng.normal(0., .1, (sessions, len(CLASSES), replicates, len(bands)))
            failed = rng.random(values.shape[:-1]) < .15
            observations[arm] = values, failed
        fast = outcome(observations, rules, draws, replicates)
        rows = []
        for i in range(sessions):
            for index, label in enumerate(CLASSES):
                for j in range(replicates):
                    for arm, (values, failed) in observations.items():
                        window = SimpleNamespace(preparation=f"{i}/{label}/{j}", session=i, arm=arm)
                        row = score_row(window, values[i, index, j], ["failed"] if failed[i, index, j] else [],
                                        rules[arm])
                        rows.append({**row, "label": label})
        slow = outcome_summary(rows)
        for arm in ARMS:
            self.assertEqual(fast["arms"][arm]["clears_gate"], slow["arms"][arm]["clears_gate"])
            for label in CLASSES:
                a = fast["arms"][arm]["classes"][label]
                b = slow["arms"][arm]["classes"][label]
                self.assertEqual(a["session_bound95"], b["session_bound95"])
                self.assertEqual(a["failed"], b["failed_readings"])
                self.assertEqual(a["calls_A"], b["correct_A" if label == "A" else "false_A"])
        for arm in ("band_1", "band_2"):
            self.assertEqual(fast["split_minus_single_A"][arm]["ci95"],
                             slow["split_minus_single_A"][arm]["session_blocked_ci95"])

    def test_blank_stop_uses_any_arm_and_respects_independent_batch_boundaries(self):
        shape = (6, 1, 3)
        read = np.zeros((*shape, 1))
        failed = np.zeros(shape, dtype=bool)
        read[1, 0, 2, 0] = -.0045
        failed[3, 0, 0] = True
        observed = qc_result({"band_1": (read, failed)}, .004, 3)
        self.assertEqual(observed["stops"], 2)
        self.assertEqual(observed["batches"], 3)


if __name__ == "__main__":
    unittest.main()
