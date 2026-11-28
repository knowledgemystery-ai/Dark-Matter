from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from early_pole_native_d8_upper_same_q_angle import finish_one, result


class ExactSameQ(unittest.TestCase):
    def test_fixed_positive_and_negative_signs(self):
        r=dict(positive_native_donor=2,side='left',node=1.,prior_angle=[9,3,6])
        self.assertEqual(result(r['prior_angle'],F(2)),F(2,7))
        v=finish_one(r,r['prior_angle'],F(1,3),'mock')
        self.assertEqual(v['sign'],1)
        self.assertEqual(v['exact_conservative_signed_panel_factor'],['1','1'])
        self.assertTrue(v['passes_fixed_angle_component_gate'])
        r.update(side='right',prior_angle=[6,3,3])
        v=finish_one(r,r['prior_angle'],F(1,3),'mock')
        self.assertEqual(v['sign'],-1)
        self.assertEqual(v['exact_conservative_signed_panel_factor'],['-2','-2'])
        self.assertTrue(v['passes_fixed_angle_component_gate'])

    def test_component_gate_is_separate_from_threshold(self):
        r=dict(positive_native_donor=2,side='left',node=1.,prior_angle=[9,3,6])
        v=finish_one(r,[18,6,12],F(3,4),'mock')
        self.assertEqual(v['observed_thresholds_original_refined'],[float(F(2,7))]*2)
        self.assertFalse(v['passes_fixed_angle_component_gate'])
        with self.assertRaisesRegex(ArithmeticError,'affine closure'):
            finish_one(r,[18,7,12],F(3,4),'mock')

    def test_frozen_two_abscissas_and_only_angles_change(self):
        p=Path(__file__).parent/'results'/'early-pole-native-d8-upper-same-q-angle-plan-2026-11-28.json'
        a,b=json.loads(p.read_bytes())
        self.assertEqual([r['side'] for r in (a,b)],['left','right'])
        self.assertEqual([r['node'] for r in (a,b)],[0.000012228939785131198,0.000012256539426087134])
        self.assertEqual(a['positive_native_donor'],b['positive_native_donor'])
        self.assertEqual(a['sources'],b['sources'])
        self.assertEqual(a['prior_angular_mesh'],[10,16,24])
        self.assertEqual(b['refined_angular_mesh'],[14,22,36])


if __name__=='__main__':
    unittest.main()
