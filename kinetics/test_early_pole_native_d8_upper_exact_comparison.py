import tempfile
import unittest
from pathlib import Path

import numpy as np

from early_pole_native_d8_upper_exact_comparison import component_boxes,run


class ExactUpperComparison(unittest.TestCase):
    def test_different_observed_mesh_extrema_for_numerator_and_denominator(self):
        T=np.ones((3,2,3,3))*np.array([[10.,12.],[2.,3.],[.5,1.]])[:,:,None,None]
        x=component_boxes(T)
        np.testing.assert_allclose(np.asarray(x['observed_ladder_ratio_low_high'])[:,:,0,0],
                                   [[2/12,3/10],[.5/3,1/2]])

    def test_original_d8_gate_rejects_missing_mesh_before_old_replay(self):
        r=Path(__file__).resolve().parent/'results'
        with tempfile.TemporaryDirectory() as w:
            with self.assertRaisesRegex(ArithmeticError,'partial'):
                run(r,Path(w))
