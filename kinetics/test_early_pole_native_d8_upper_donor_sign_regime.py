from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from early_pole_native_d8_upper_donor_sign_regime import cutoff


class DonorHalfLine(unittest.TestCase):
    def test_no_root_or_exact_isolated_root(self):
        self.assertIsNone(cutoff([3,1,2],F(1,2)))
        self.assertIsNone(cutoff([3,1,2],F(3,4)))
        z=cutoff([3,1,2],F(1,4))
        self.assertEqual(z,F(3,2))
        for delta,sg in ((F(1,10),-1),(F(-1,10),1)):
            self.assertEqual(F(3,4)+(z+delta)*(F(1,2)-1),F(sg,20))

    def test_original_and_refined_cutoffs(self):
        a=json.loads((Path(__file__).parent/'results'/'early-pole-native-d8-upper-donor-sign-regime-2026-11-28.json').read_bytes())
        for m,P,N in zip(a['existing_meshes'],(78,156),(74,148),strict=True):
            self.assertEqual(m['all_nonnegative_donor_gain_count'],P)
            self.assertEqual(m['nominal_loss_count'],N)
            self.assertEqual(m['conditional_gain_count'],0)
            self.assertTrue(all(F(x['cutoff_exact'])<7955 and F(x['exact_native_over_cutoff'])>95000
                                for x in m['negative_node_donor_cutoff_extrema']))
        l,r=a['refined_same_q']
        self.assertEqual(l['exact_original_refined_donor_cutoffs'],[None,None])
        self.assertTrue(l['all_nonnegative_donor_gain'])
        both=list(map(F,r['exact_original_refined_donor_cutoffs']))
        self.assertTrue(all(7954<x<7955 for x in both))
        self.assertLess(abs(both[0]/both[1]-1),F('1e-9'))


if __name__=='__main__':
    unittest.main()
