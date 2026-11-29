import json
from pathlib import Path
import unittest


class ParentTangent(unittest.TestCase):
    def test_parent_direction_is_negative_and_resolved_at_each_clock(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-parent-feedback-tangent-2026-11-29.json'
        r=json.loads(p.read_bytes())['cases']
        for a,b in zip(r[::2],r[1::2],strict=True):
            self.assertEqual((a['clock'],b['clock']),(.01,.02))
            self.assertLess(a['rhs_parent_only_number_slope_derivative'],0.)
            self.assertLess(b['rhs_parent_only_number_slope_derivative'],-500.)
            self.assertLess(max(a['centered_relative_residuals']+b['centered_relative_residuals']),1e-8)
            self.assertGreater(b['rhs_parent_only_cold_slope_derivative']/b['rhs_parent_only_number_slope_derivative'],.999)
        self.assertLess(abs(r[1]['rhs_parent_only_number_slope_derivative']/r[3]['rhs_parent_only_number_slope_derivative']-1.),.03)
