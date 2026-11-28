from pathlib import Path
import json
import unittest
import numpy as np

from one_to_two_energy_remap_feasibility import reproject


class EnergyRemapFeasibility(unittest.TestCase):
    def test_fixed_count_capacity_and_infeasible_stencil(self):
        e=np.array([[1.,1.],[3.,3.]])
        r=np.array([[3.,0.],[1.,1.]])
        a,b=reproject(e,r,np.array([2.,2.]))
        np.testing.assert_array_equal(b,[False,True])
        np.testing.assert_allclose(a,[[2.,0.],[2.,1.]])
        np.testing.assert_allclose(np.sum(a,axis=0),np.sum(r,axis=0))

    def test_real_archived_stencils_retain_a_small_residual_only(self):
        d='2026-11-28'
        f=Path(__file__).parent/'results'/f'one-to-two-energy-remap-feasibility-{d}.json'
        a=json.loads(f.read_bytes())
        self.assertEqual(len(a['rows']),30)
        for r in a['rows']:
            for k in ('initial','terminal'):
                self.assertLess(abs(r[k]['remaining_relative_defect']),2e-14)
                self.assertEqual([x['impossible_events'] for x in r[k]['forward_inverse']],[0,0])
