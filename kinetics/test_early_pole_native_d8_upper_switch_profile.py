from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from early_pole_native_d8_upper_switch_profile import KNOTS, SAFE_UPWARD_SECANT, TUBE, profile


class LocalSwitch(unittest.TestCase):
    def test_exact_shared_smooth_interpolant_knots_and_bounds(self):
        a=KNOTS[0][0]
        b=KNOTS[-1][0]
        for q,x in KNOTS:
            self.assertEqual(profile(q),TUBE*x)
        for i in range(401):
            self.assertLessEqual(abs(profile(a+(b-a)*i/400)),TUBE)
        self.assertEqual(profile(a-1),0)
        self.assertEqual(profile(b+1),0)

    def test_separated_local_and_total_sign_stability(self):
        a=json.loads((Path(__file__).parent/'results'/'early-pole-native-d8-upper-switch-profile-2026-11-28.json').read_bytes())
        for m,row in enumerate(a['sampled_meshes'],1):
            self.assertEqual(row['mesh'],m)
            self.assertEqual(len(row['original']['changes']),1)
            self.assertEqual(len(row['common_smooth_witness']['changes']),3)
            self.assertEqual(row['original']['counts'],row['common_smooth_witness']['counts'])
            x=F(row['reverse_pair_infimum'])
            r=F(row['total_loss_strict_arbitrary_node_radius'])
            self.assertTrue(F(row['first_single_sign_infimum'])<x<TUBE<F('0.02')<r)
            self.assertGreater(r/x,23 if m==1 else 34)
            self.assertLess(abs(row['smooth_witness_net']/row['old_net']-1),1e-5)
            self.assertGreater(F(row['smallest_exact_threshold_secant']),SAFE_UPWARD_SECANT)


if __name__=='__main__':
    unittest.main()
