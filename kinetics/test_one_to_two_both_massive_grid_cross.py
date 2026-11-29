import json
from pathlib import Path
import unittest

from one_to_two_both_massive_grid_cross_receipt import run


class DualMassReceiverLadder(unittest.TestCase):
    def test_original_chart_and_grid_sensitivity(self):
        p=Path(__file__).parent/'results'
        r=run(p/'both-massive-receiver-ladder-2026-11-29',p/'one-to-two-both-massive-fixed-flow-2026-11-29.json')
        self.assertEqual(r,json.loads((p/'one-to-two-both-massive-receiver-ladder-2026-11-29.json').read_bytes()))
        a,b=r['dual_mass_cases']
        for v in a['receivers']:
            for q in v['cases']:
                self.assertLess(q['relative_cold_change'],0)
                self.assertGreater(abs(q['late_N_relative_to_G240']),.03)
        for v in b['receivers']:
            for q in v['cases']:
                self.assertGreater(q['relative_cold_change'],.3)
                self.assertLess(abs(q['late_N_relative_to_G240']),.0005)
