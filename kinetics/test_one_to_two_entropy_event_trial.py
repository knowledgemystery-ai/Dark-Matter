import unittest
import numpy as np
from one_to_two_entropy_event_trial import model, pair_logits


class EntropyEventTrialTest(unittest.TestCase):
    def test_capacity_mixed_and_inactive_coordinates(self):
        x,blocked=pair_logits(np.array([0.,1.]),np.array([0,0,0]),np.array([0.,.5,1.]),False)
        np.testing.assert_array_equal(x,[0,0,1])
        np.testing.assert_array_equal(blocked,[False,True,False])
        p,_=pair_logits(np.array([0.,2.]),np.array([0,0,0]),np.array([0.,.5,1.]),True)
        np.testing.assert_allclose(p,[0,0,2])

    def test_common_thermal_and_random_boundary_rates(self):
        for g in range(3):
            a=model(g).gate()
            self.assertLess(a['common_T_all_events_max_relative_gross_residual'],2e-12)
            self.assertGreater(a['random_fixture_paired_checks']['blocked_mixed_fermion_stencils'],0)
            self.assertLess(a['random_fixture_paired_checks']['relative_gross_energy_defect'],2e-13)
            self.assertGreaterEqual(a['physical_boundary_min_scalar_empty'],0)
            self.assertGreaterEqual(a['physical_boundary_min_fermion_empty'],0)
            self.assertLessEqual(a['physical_boundary_max_fermion_full'],0)
