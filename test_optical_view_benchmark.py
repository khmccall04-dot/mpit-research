import unittest

import numpy as np

from optical_view_benchmark import view_selections


class OpticalViewBenchmarkTest(unittest.TestCase):
    def test_held_out_angles_and_equal_budget_strategies(self):
        heldout_by_fold = []
        for offset in range(5):
            holdout, selections = view_selections(offset)
            heldout_by_fold.extend(holdout)
            self.assertEqual(len(holdout), 18)
            np.testing.assert_array_equal(np.diff(holdout), 5)
            self.assertEqual(len(selections), 13)
            for strategy, train in selections:
                self.assertEqual(len(np.unique(train)), len(train))
                self.assertEqual(len(np.intersect1d(train, holdout)), 0)
                self.assertIn(len(train), (18, 36, 72))
                if strategy == 'clustered':
                    self.assertLess(2 * (train[-1] - train[0]), 90)
                elif len(train) == 18:
                    np.testing.assert_array_equal(np.diff(train), 5)
        np.testing.assert_array_equal(np.sort(heldout_by_fold), np.arange(90))


if __name__ == '__main__':
    unittest.main()
