from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from electron_backscatter import ATOMIC_NUMBERS, run_electron_backscatter


class ElectronBackscatterTest(unittest.TestCase):
    def test_exact_energy_source_inheritance_and_gold_metadata(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / 'tables'
            source.mkdir()
            for symbol, atomic_number in ATOMIC_NUMBERS.items():
                (source / f'{symbol}.txt').write_text(
                    f'{symbol} (Z={atomic_number})\n\nE(keV)\tη(%)\tReference\n'
                    '19\t10\t(3) preparation note\n20.2\t99\t\n20\t20\t\n'
                    '20\t22\t(7)\trow note\n',
                    encoding='utf-8',
                )
            path, report = run_electron_backscatter(source, root / 'runs')
            self.assertEqual(report['observations'], 18)
            self.assertEqual(report['elements']['Au']['atomic_number_used'], 79)
            self.assertEqual(report['source_metadata_corrections'], [])
            self.assertAlmostEqual(report['elements']['Au']['predicted_percent'], 48.699637)
            self.assertEqual(report['rows'][0]['source_reference'], 3)
            self.assertEqual(report['rows'][0]['source_block_qualifier'], 'preparation note')
            self.assertEqual(report['rows'][1]['source_reference'], 7)
            self.assertEqual(report['rows'][1]['source_row_comments'], ['row note'])
            with np.load(path / 'observations.npz', allow_pickle=False) as data:
                np.testing.assert_array_equal(data['measured_percent'], [20, 22] * 9)
            (source / 'Au.txt').write_bytes((source / 'W.txt').read_bytes())
            with self.assertRaisesRegex(ValueError, 'Au.txt: unexpected atomic number 74'):
                run_electron_backscatter(source, root / 'runs')


if __name__ == '__main__':
    unittest.main()
