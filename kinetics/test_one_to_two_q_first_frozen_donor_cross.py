import json
from pathlib import Path
import unittest


class FrozenDonorCross(unittest.TestCase):
    def test_trajectory_effect_and_separate_projection_effect(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-frozen-donor-cross-2026-11-29.json'
        r=json.loads(p.read_bytes())
        self.assertLess(r['max_relative_timestep_number_change'],1.1e-5)
        for trial in r['cases']:
            early,late=trial['clocks']
            self.assertTrue(1 < early['projected_to_evolving'] < 1.02)
            self.assertTrue(7.3 < late['projected_to_evolving'] < 7.5)
            self.assertTrue(12 < late['continuum_to_projected'] < 13)
            self.assertEqual(late['gross_energy_limiter_fraction'],0)
