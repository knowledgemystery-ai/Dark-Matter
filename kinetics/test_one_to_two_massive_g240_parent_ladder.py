import json
from pathlib import Path
import unittest

from one_to_two_massive_g240_parent_ladder_receipt import run


class ParentBasisTest(unittest.TestCase):
    def test_retained_mother_ladder(self):
        p=Path(__file__).parent/'results'
        name='massive-g240-parent-ladder-2026-11-29'
        r=run(p/name,p)
        self.assertEqual(r,json.loads((p/f'one-to-two-{name}.json').read_bytes()))
        for a in r['alternatives']:
            self.assertLess(a['time_refinement_max_N_change'],3e-5)
            for v in a['cases']:
                x,y=v['clocks']
                self.assertGreater(y['N'],x['N'])
                self.assertLess(y['cold_N_q003'],x['cold_N_q003'])
                self.assertLess(y['direct_cold_slope'],0)
                self.assertTrue(.49<y['closed_over_held']<.51)
