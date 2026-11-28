import json
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_d8_upper_first_q import DATE,run


class UpperFirstQ(unittest.TestCase):
    def test_full_archive_replay_and_smaller_second_observed_increment(self):
        p=Path(__file__).resolve().parent/'results'
        t=run(p)
        self.assertEqual(t,json.loads((p/f'early-pole-native-d8-upper-first-q-{DATE}.json').read_bytes()))
        a=np.asarray(t['ladder_mean_increment_lo_hi'])
        self.assertTrue(np.all(a[...,0]>0.))
        self.assertTrue(np.all(a[1,:,:,1]<a[0,:,:,0]))
        self.assertAlmostEqual(a[1,0,0,0]*1e9,33.36,places=2)
