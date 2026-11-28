import json
from pathlib import Path
import unittest

import numpy as np

D=Path(__file__).parent/'results'


class TestUpperScalarCross(unittest.TestCase):
    def test_distinct_upper_two_mesh_donor_factor(self):
        a=json.loads((D/'early-pole-native-d8-upper-scalar-cross-2026-11-28.json').read_bytes())
        self.assertEqual(a['q'],[1.0689130895889085e-5,1.5e-5])
        self.assertLess(a['paired_cross_relative_difference'],2e-13)
        for r in a['by_mesh']:
            for b in r['D8_over_D4_by_moment']:
                f=np.asarray(b['multiplicative_occupation_factor'])
                k=np.asarray(b['multiplicative_kernel_factor'])
                self.assertTrue(np.all(f>1.06))
                np.testing.assert_allclose(f*k,b['native_ratio'],atol=0,rtol=5e-15)


if __name__=='__main__':
    unittest.main()
