import json
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestMixedTensor(TestCase):
    def test_tensor_reconstructs_both_cross_directions(self):
        p=Path(__file__).parent/'results'/'fd-portal-nonthermal-mixed-tangent-2026-11-29.json'
        cases=json.loads(p.read_bytes())['cases']
        for c in cases.values():
            s=c['source']
            t=np.array(s['derivative_feedback_per_original_dark_count'])
            self.assertEqual(t.shape,(2,4,2,3))
            denom=np.asarray(s['linear_per_original_dark_count']).sum(axis=0)
            np.testing.assert_allclose(t[:,3],t[:,:3].sum(axis=1),rtol=4e-12,atol=1e-22)
            off=np.stack((t[0,:,1],t[1,:,0]))/denom
            np.testing.assert_allclose(c['cross_relative_to_combined_linear'],off)
            np.testing.assert_allclose(s['mixed_relative_to_combined_linear'],off.sum(axis=0))
