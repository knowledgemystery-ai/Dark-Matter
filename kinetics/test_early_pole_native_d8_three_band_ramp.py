from fractions import Fraction as F
import json
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_d8_three_band_ramp import exact_window,ledgers

D=Path(__file__).parent/'results'


class TestSharedHeldRamp(unittest.TestCase):
    def test_strict_inequalities_and_not_an_unresolved_constant(self):
        a=exact_window([({'edge':'lo'},F(1),F(2)),({'edge':'hi'},F(3),F(-4))])
        x,y=a['interval']
        self.assertGreater(F(x),F(-1,2))
        self.assertLess(F(y),F(3,4))
        with self.assertRaisesRegex(ArithmeticError,'already strictly pass'):
            exact_window([('nominal',F(0),F(2))])

    def test_panel_method_reverses_conservative_selector(self):
        a=np.array([[[2.,1.,1.]]*3])
        b=np.array([[[3.,1.25,1.75]]*3])
        x=list(ledgers(a,b,[F(1,4)],F(2),1))[0]
        y=list(ledgers(a,b,[F(1,4)],F(1,4),-1))[0]
        self.assertEqual(x,(0,F(3,4),F(1,2)))
        self.assertEqual(y,(0,F(9,16),F(-7,64)))

    def test_pinned_full_scopes_and_identical_ramp_limiters(self):
        a=json.loads((D/'early-pole-native-d8-three-band-ramp-2026-11-28.json').read_bytes())
        self.assertEqual(a['panel_counts_by_aperture'],[[10,15,34],[10,24,52],[16,31,38]])
        u,v=a['strict_ramp_windows']
        self.assertEqual(u['interval'],v['interval'])
        self.assertEqual([u['lower_limiter']['level'],u['upper_limiter']['level']],[2,8])
        self.assertGreater(a['q'][2][0],a['q'][1][1])


if __name__=='__main__':
    unittest.main()
