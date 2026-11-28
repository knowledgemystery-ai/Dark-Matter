import json
from pathlib import Path
import unittest

import numpy as np

D=Path(__file__).parent/'results'


class TestMiddleScalarCross(unittest.TestCase):
    def test_all_matching_component_decompositions(self):
        p=D/'early-pole-native-d8-middle-scalar-cross-2026-11-28.json'
        a=json.loads(p.read_bytes())
        self.assertEqual(a['q'],[5e-6,8e-6])
        self.assertEqual(a['levels'],[2,4,8])
        self.assertLess(a['maximum_observed_paired_relative_spread'],2e-13)
        for row in a['by_mesh']:
            for m in row['D8_over_D4_by_moment']:
                f=np.asarray(m['multiplicative_occupation_factor'])
                k=np.asarray(m['multiplicative_kernel_factor'])
                np.testing.assert_allclose(f*k,m['native_ratio'],atol=0.,rtol=5e-15)

    def test_opposite_scalar_factor_direction_between_bands(self):
        a=json.loads((D/'early-pole-native-d8-middle-scalar-cross-2026-11-28.json').read_bytes())
        r=a['number_scalar_factor_cross_band_contrast']
        self.assertEqual(r['central_q'],[3e-6,5e-6])
        self.assertEqual(r['signs_from_unity_central'],[[-1,-1],[-1,-1]])
        self.assertEqual(r['signs_from_unity_middle'],[[1,1],[1,1]])


if __name__=='__main__':
    unittest.main()
