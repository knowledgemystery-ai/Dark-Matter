import json
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_cold_common_profile_order import DATE,audit,run


class CommonProfileOrder(unittest.TestCase):
    def test_positive_combinations_and_sharp_concentration(self):
        a=np.asarray([[.8,.7,.5],[.4,.3,.2]])
        b=np.ones_like(a)
        x=np.stack([np.stack((a,b))]*2)
        result=audit(x)
        for n in (np.array([0.,0.]),np.array([5.,3.]),np.array([1.,0.])):
            self.assertTrue(np.all(n@a <= np.array(result['two_mesh_uniform_ratio_upper'])*(n@b)+1e-15))
        np.testing.assert_allclose(result['two_mesh_uniform_ratio_upper'],a[0])

    def test_two_complete_charts_and_distinct_raw_witness(self):
        p=Path(__file__).resolve().parent/'results'
        a=run(p)
        self.assertEqual(a,json.loads((p/f'early-pole-native-cold-common-profile-order-{DATE}.json').read_bytes()))
        self.assertEqual(len(a['shared_edges']),14)
        self.assertTrue(all(v<1. for v in a['weighted']['two_mesh_uniform_ratio_upper']))
        self.assertTrue(all(v>1. for v in a['raw_kernel_counterfactual']['two_mesh_uniform_ratio_upper']))
        self.assertTrue(all(d2>0.>d4 for d2,d4 in a['raw_lowest_interval_example_number_net_D2_D4']))
