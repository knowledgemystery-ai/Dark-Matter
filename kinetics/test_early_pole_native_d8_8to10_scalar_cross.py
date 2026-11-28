from pathlib import Path
import unittest
import json

import numpy as np

from early_pole_native_d8_8to10_scalar_cross import attribution


class ExactScalarCross(unittest.TestCase):
    def test_symmetric_donor_kernel_product(self):
        x=np.asarray([2.,3.]);k=np.asarray([5.,7.])
        t=np.array([[[5.,7.],[10.,21.]],[[15.,14.],[30.,42.]]])
        a=attribution(t,0,1)
        np.testing.assert_allclose(a['native_weighted_ratio'],[6.,6.])
        np.testing.assert_allclose(a['symmetric_scalar_donor_factor'],x)
        np.testing.assert_allclose(a['symmetric_held_kernel_factor'],[3.,2.])

    def test_verified_complete_crossed_table(self):
        f=Path(__file__).parent/'results'/'early-pole-native-d8-8to10-scalar-cross-2026-11-28.json'
        x=json.loads(f.read_bytes())
        self.assertEqual(x['chart_levels'],[2,4,8])
        self.assertEqual(x['aperture'],[8e-6,1e-5])
        for mesh in x['by_mesh']:
            B=np.asarray(mesh['all_crossed'])
            self.assertEqual(B.shape,(3,3,2))
            self.assertTrue(np.isfinite(B).all() and np.min(B)>0.)
            for j,t in enumerate(mesh['contrasts']):
                np.testing.assert_allclose(t['native_weighted_ratio'],B[j+1,j+1]/B[j,j],rtol=6e-14)
                np.testing.assert_allclose(t['native_weighted_ratio'],np.array(t['symmetric_scalar_donor_factor'])*
                                           np.array(t['symmetric_held_kernel_factor']),rtol=6e-14)

    def test_sampled_gain_and_conditional_shape(self):
        r=Path(__file__).parent/'results'
        d='2026-11-28'
        x=json.loads((r/f'early-pole-native-d8-8to10-first-q-{d}.json').read_bytes())
        for case in x['both_mesh_hull']:
            for y in case:
                self.assertTrue(all(y[k][0]>0 for k in
                                    ('D4_minus_D2','D8_minus_D4','first_minus_second_increment')))
        j=json.loads((r/f'early-pole-native-d8-8to10-sampled-sign-{d}.json').read_bytes())
        for z,n in zip(j['nodes'],(120,240),strict=True):
            self.assertEqual(z['sampled_number_factors']['counts'],[0,0,n])
            self.assertEqual(z['sampled_number_factors']['adjacent_sample_sign_changes'],[])


if __name__=='__main__':
    unittest.main()
