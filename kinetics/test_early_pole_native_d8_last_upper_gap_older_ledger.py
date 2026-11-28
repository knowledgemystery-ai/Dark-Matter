from fractions import Fraction as F
import json
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_d8_last_upper_gap_older_ledger import panel_hold, SPAN


class GapOlder(unittest.TestCase):
    def test_short_exact_box(self):
        a=np.ones([1,3,3])
        a[:,:,1]=2.
        a[:,:,2]=1.
        z=panel_hold(a,a,F(1))
        self.assertEqual([x['exact_held_net_bounds'] for x in z],[['-1','-1']]*3)
        self.assertEqual([x['sign'] for x in z],[-1]*3)
        with self.assertRaisesRegex(ArithmeticError,'discrepancy gate'):
            panel_hold(a,a*1.001,F(1))

    def test_published_exact_old_gap_only(self):
        p=Path(__file__).parent/'results'/'early-pole-native-d8-last-upper-gap-older-ledger-2026-11-28.json'
        x=json.loads(p.read_bytes())
        self.assertEqual(x['aperture'],SPAN)
        for i,z in zip((2,4),x['charts'],strict=True):
            self.assertEqual(z['level'],i)
            self.assertEqual(z['exact_panels'],{2:2,4:6}[i])
            self.assertTrue(all(t['sign']==-1 and F(t['exact_held_net_bounds'][1])<0
                                for t in z['weighted_held_per_moment']))
            self.assertTrue(all(0<=t<6e-5 for t in z['paired_max_component_difference_by_weighting']))
        for weighting in x['contrasts']:
            self.assertTrue(np.min(weighting['D4_minus_D2_gross_mean_q_by_mesh'])>0)


if __name__=='__main__':
    unittest.main()
