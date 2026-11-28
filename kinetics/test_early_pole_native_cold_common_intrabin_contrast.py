import json
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_cold_common_intrabin_contrast import DATE,caps,run


class CommonIntrabin(unittest.TestCase):
    def test_opposing_forward_inverse_extrema_are_used(self):
        A=np.ones((2,2,1,3,2))
        A[:,0,:,:,0]=.8
        A[:,1,:,:,0]=1.2
        A[:,:,:,:,1]=.05
        x=caps(A,[1.,2.])
        np.testing.assert_allclose(x['uniform_maximum_contrast_by_moment'],[1.25/.85]*3)

    def test_replay_held_three_moment_budgets(self):
        p=Path(__file__).resolve().parent/'results'
        a=run(p)
        self.assertEqual(a,json.loads((p/f'early-pole-native-cold-common-intrabin-contrast-{DATE}.json').read_bytes()))
        b=a['bounds']
        self.assertGreater(b['uniform_maximum_contrast_by_moment'][0],1.02558)
        self.assertTrue(1.001519<b['uniform_maximum_contrast_by_moment'][2]<1.001520)
        self.assertEqual(b['limiting_interval_for_absolute_log_Lipschitz'],[1,1,0])
