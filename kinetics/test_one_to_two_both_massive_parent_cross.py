import json
from pathlib import Path
import unittest

from one_to_two_both_massive_parent_cross import run


class ParentCounterfactual(unittest.TestCase):
    def test_four_corners_and_affine_event_identity(self):
        p=Path(__file__).parent/'results'
        a=run(p)
        self.assertEqual(a,json.loads((p/'one-to-two-both-massive-parent-cross-2026-11-29.json').read_bytes()))
        light,heavy=a['cases']
        self.assertLess(light['cases'][0]['cold_rate_by_thermal_closed_mother'][1],-100)
        self.assertGreater(light['cases'][1]['cold_rate_by_thermal_closed_mother'][0],100)
        for x in heavy['cases']:
            y,z=x['cold_rate_by_thermal_closed_mother']
            self.assertGreater(y,0)
            self.assertLess(z,0)
            self.assertLess(x['affine_relative_residual'],3e-14)
