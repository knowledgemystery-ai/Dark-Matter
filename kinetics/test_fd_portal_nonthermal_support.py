from unittest import TestCase

import numpy as np

from fd_portal_finite_nonthermal_bath import q_grid


class ExtendedRadialGrid(TestCase):
    def test_interior_knots_are_unchanged(self):
        for n in (8,256,512):
            base=q_grid(n,64)
            for limit in (80.,96.,112.):
                extended=q_grid(n,limit)
                np.testing.assert_array_equal(extended[:n+1],base)
                self.assertEqual(extended[-1],limit)
                steps=np.diff(np.arcsinh(extended/3))
                self.assertTrue(np.all(steps>0))
                self.assertLessEqual(steps[-1],steps[0]*(1+1e-12))
                np.testing.assert_allclose(steps[:-1],steps[0],rtol=2e-13)

    def test_cut_discards_only_knots_past_the_new_edge(self):
        base=q_grid(512,64)
        truncated=q_grid(512,48)
        np.testing.assert_array_equal(truncated[:-1],base[base<48])
        self.assertEqual(truncated[-1],48.)

    def test_rejects_outside_declared_sweep(self):
        for value in (31.9,113.,np.nan):
            with self.assertRaises(ValueError):
                q_grid(16,value)
