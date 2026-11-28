"""Check matched source gates without asserting receiving-grid convergence."""
import json
from pathlib import Path
import unittest

import numpy as np


class ReceivingRefinement(unittest.TestCase):
    def test_receiving_and_timestep_separated(self):
        root = Path(__file__).parent/'results'
        r = json.loads((root/'one-to-two-q-first-receiving-flow-2026-11-28.json').read_bytes())
        self.assertEqual(r['q_cuts'], [.001, .003, .01, .1])
        self.assertEqual([k['receiving_shells'] for k in r['charts']], [150, 180, 240])
        values = []
        for chart in r['charts']:
            trials = chart['clocks']
            self.assertEqual([t['step_count'] for t in trials], [8000, 16000])
            frac = np.asarray([t['fractional_shell_cumulative_shares'] for t in trials])
            self.assertTrue((np.diff(frac,axis=1) >= 0).all())
            self.assertTrue(((frac >= 0) & (frac <= 1)).all())
            self.assertLess(np.max(np.abs(frac[0]-frac[1])), 1e-4)
            self.assertLess(chart['relative_number_timestep_change'], 1e-4)
            values.append(trials[-1]['generated'])
        self.assertAlmostEqual(1 - min(values)/max(values), r['relative_number_grid_spread'])
        self.assertGreater(r['relative_number_grid_spread'], .1)
