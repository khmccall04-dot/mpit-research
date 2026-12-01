"""Verify complete archived studies and adversarial variants with an intact count hash."""

from copy import deepcopy
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from audit_regularization_study import audit_regularization_study
from mpit import MU, chord_data, phantom
from regularization_design import PHANTOMS
from regularization_study import run_regularization_study


class RegularizationAuditTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.root = Path(temp.name)
        cls.angles = np.arange(12) * 15.0
        cls.phantoms = {name: (chord_data(cls.angles, disks=disks), phantom(disks=disks))
                        for name, disks in PHANTOMS.items()}
        cls.complete, _ = run_regularization_study(cls.angles, cls.phantoms, MU, cls.root)
        cls.manifest = json.loads((cls.complete / 'manifest.json').read_text(encoding='utf-8'))

    def test_rejects_empty_missing_duplicate_and_altered_material_scores(self):
        keys = ('selection', 'holdout_summaries', 'development_trials', 'holdout_trials')
        scratch = self.root / 'scratch'
        scratch.mkdir()
        shutil.copyfile(self.complete / 'counts.npz', scratch / 'counts.npz')
        for mutation, error in (('empty', ValueError), ('missing', ValueError), ('duplicate', ValueError),
                                ('per-material', AssertionError)):
            with self.subTest(mutation=mutation):
                report = deepcopy(self.manifest)
                if mutation == 'empty':
                    for key in keys:
                        report[key] = []
                elif mutation == 'missing':
                    for key in keys:
                        report[key] = [row for row in report[key]
                                       if (row['spectrum'], row['photons_per_ray_total']) != ('near_parallel', 20000)]
                elif mutation == 'duplicate':
                    report['holdout_trials'].append(report['holdout_trials'][0])
                else:
                    report['development_trials'][0]['candidates'][0]['rmse_by_material'][0] += .01
                (scratch / 'manifest.json').write_text(json.dumps(report), encoding='utf-8')
                with self.assertRaises(error):
                    audit_regularization_study(scratch)
        baseline = audit_regularization_study(self.complete)
        self.assertEqual(baseline['scores_by_split'], {'development': 1296, 'holdout': 864})
        self.assertEqual(baseline['successful_reconstructions'], 2160)

    def test_failed_reconstructions_remain_in_the_design_and_means(self):
        class ZeroDraw:
            def binomial(self, allocations, probability):
                return np.zeros(np.broadcast_shapes(allocations.shape, probability.shape), dtype=np.int32)

        with patch('regularization_study.np.random.default_rng', return_value=ZeroDraw()):
            path, report = run_regularization_study(self.angles, self.phantoms, MU, self.root)
        self.assertIsNone(report['selection'][0]['selected_strength'])
        self.assertIsNone(report['holdout_summaries'][0]['mean_rmse']['band_1'])
        checked = audit_regularization_study(path)
        self.assertEqual(checked['outcomes'], {'failed': 1944, 'skipped': 216})
        self.assertEqual(checked['successful_reconstructions'], 0)


if __name__ == '__main__':
    unittest.main()
