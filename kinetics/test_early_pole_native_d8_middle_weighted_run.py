import tempfile
import unittest
from pathlib import Path

from early_pole_native_d8_middle_weighted_run import context,work,finish


class NativeD8MiddleWeight(unittest.TestCase):
    def test_only_identical_middle_coarse_seed_and_partial_failure(self):
        r=Path(__file__).resolve().parent/'results'
        with tempfile.TemporaryDirectory() as d:
            w=Path(d)
            for m in (1,2):
                c,P=context(r,m)
                self.assertEqual(c[0]['exact_scope'],'D8-middle-weighted-only')
                self.assertEqual(len(P['exact_clipped_panel_ids']),52)
                work(r,w/f'mesh{m}',m,True)
            self.assertEqual(len(list((w/'mesh1').glob('upper-093-*.json'))),4)
            self.assertFalse(list((w/'mesh2').glob('upper-*.json')))
            with self.assertRaisesRegex(ArithmeticError,'both complete pairs'):
                finish(r,w)
