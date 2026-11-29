import json
from pathlib import Path
import unittest

from one_to_two_massive_donor_live_grid240_receipt import run


class LiveG240Test(unittest.TestCase):
    def test_counts_sign_and_two_lattice_refinements(self):
        p=Path(__file__).parent/'results'
        u=run(p,p)
        self.assertEqual(u,json.loads((p/'one-to-two-massive-donor-closed-g240-2026-11-29.json').read_bytes()))
        self.assertLess(u['two_time_late_relative_change'],1e-4)
        for a in u['cases']:
            self.assertLess(a['recomputed_late_direct_cold_rate'],0)
            self.assertGreater(a['late_total_rate'],0)
            x=a['clocks'][-1]
            self.assertTrue(.50<x['closed_over_held_180_240'][1]<.505)
            self.assertLess(abs(x['multiplicative_chart_closure_interaction']-1),.005)
