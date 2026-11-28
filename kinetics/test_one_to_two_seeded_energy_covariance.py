from pathlib import Path
import json
import unittest
import numpy as np

from one_to_two_partial_burst_control import daughter_seed, kernel
from one_to_two_seeded_energy_covariance import independent


class SeededEnergyCovariance(unittest.TestCase):
    def test_empty_and_populated_initial_rate(self):
        k=kernel(0)
        self.assertEqual(independent(k,np.zeros(2*k.nq),True),(0.,0.))
        p,c=independent(k,np.r_[np.zeros(k.nq),daughter_seed(k,.99)],True)
        self.assertEqual(p,0)
        self.assertGreater(c,0)

    def test_terminal_attribution_retains_both_contributions(self):
        d='2026-11-28'
        r=json.loads((Path(__file__).parent/'results'/f'one-to-two-seeded-energy-covariance-{d}.json').read_bytes())
        self.assertEqual(len(r['original_moment_covariances']),15)
        a=next(x for x in r['original_moment_covariances'] if x['grid_index']==2 and x['xi']==.99)['cases'][0]
        p,c=a['terminal_scalar_and_fermion_covariance']
        self.assertLess(p,0)
        self.assertGreater(c,1)
        self.assertLess(a['terminal_independent_relative_error'],2e-10)
