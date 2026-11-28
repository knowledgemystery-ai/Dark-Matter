from pathlib import Path
import gzip
import json
import unittest

import numpy as np

from one_to_two_partial_burst_control import daughter_seed, kernel
from one_to_two_partial_burst_receipt import load_case, terminal_energy


class PartialBurstControl(unittest.TestCase):
    def test_seed_number_cube_and_empty_scalar_ignition_rhs(self):
        k=kernel(0)
        a=daughter_seed(k,1.)
        b=daughter_seed(k,.8)
        self.assertAlmostEqual(np.dot(k.chi_volume,b)/np.dot(k.chi_volume,a),.8**3,places=10)
        self.assertEqual(float(np.max(daughter_seed(k,0.))),0.)
        y=np.r_[np.zeros(k.nq),a]
        np.testing.assert_array_equal(k.rhs(0.,y,True),k.rhs(0.,y,False))

    def test_energy_deposition_counterexample_replays(self):
        path=Path(__file__).resolve().parent/'results'
        d='2026-11-28'
        _,raw,_=load_case(path/f'fixed-bath-partial-burst-traces-{d}',2,3,False,True)
        test=terminal_energy(kernel(2),raw['cases'][0])
        self.assertGreater(test['deposition_defect_relative_to_gross_event_energy'],.03)
        self.assertLess(test['reconstruction_relative_gross_error'],2e-13)
        with gzip.open(path/f'one-to-two-partial-burst-fixed-bath-{d}.json.gz','rb') as file:
            ref=json.load(file)
        p=next(k for k in ref['projections'] if k['xi']==.99)
        self.assertEqual(test,p['terminal_energy_by_grid'][2][0])
        t=next(r for r in p['finite_time'] if r['age']==.03)
        self.assertFalse(t['observed_number_and_ratio_agree_at_5pct'])
        self.assertGreater(t['paired_relative_number_spread'],.9)
