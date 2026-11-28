import json
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_d8_central_weight_cross import DATE,crossed,run


class CentralWeightCross(unittest.TestCase):
    def test_reciprocal_log_factorization_of_multiplicative_table(self):
        a=np.array([11.,6.])
        f=np.array([3.,2.])
        Y=(a[:,None]*f[None,:])[:,:,None]
        t=crossed(Y,0,1)
        np.testing.assert_allclose(t['native_ratio'],[4./11])
        np.testing.assert_allclose(t['multiplicative_occupation_factor'],[2./3])
        np.testing.assert_allclose(t['multiplicative_kernel_factor'],[6./11])

    def test_all_three_completed_same_band_charts(self):
        p=Path(__file__).resolve().parent/'results'
        r=p/f'early-pole-native-d8-central-weight-cross-{DATE}.json'
        z=run(p)
        self.assertEqual(z,json.loads(r.read_bytes()))
        for m in z['by_mesh']:
            self.assertTrue(.20274<m['raw_D8_over_D4'][0]<.20275)
            self.assertTrue(.17624<m['raw_D8_over_D4'][1]<.17626)
            self.assertTrue(all(v<.005 for v in m['D8_over_D4']['fraction_of_native_log_change_from_explicit_occupation']))
