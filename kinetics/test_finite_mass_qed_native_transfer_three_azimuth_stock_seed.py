import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from finite_mass_qed_native_transfer_three_azimuth_candidate_panel_compare import run

D=Path(__file__).parent/'results'
S=D/'native-transfer-three-azimuth-seed'
P=S/'stock-mesh2-panels-000-001.jsonl'


class TestStockSeed(unittest.TestCase):
    def test_original_whole_panels(self):
        actual=run(D,P,S,[0,1])
        exact=json.loads((D/'native-fine-transfer-three-azimuth-stock-seed-comparison-2026-11-28.json').read_bytes())
        self.assertEqual(actual,exact)
        self.assertTrue(all(x['passes_local_unchanged_tolerance'] for x in actual['comparisons']))
        self.assertLess(max(x['max_moment_difference'] for x in actual['comparisons']),6.5e-11)

    def test_no_incomplete_panel(self):
        with TemporaryDirectory() as t:
            q=Path(t)/'incomplete.jsonl'
            q.write_bytes(P.read_bytes()[:-5])
            with self.assertRaisesRegex(ArithmeticError,'missing stock'):
                run(D,q,S,[0,1])


if __name__=='__main__':
    unittest.main()
