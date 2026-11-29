import json
from pathlib import Path
import unittest


class WidthRemap(unittest.TestCase):
    def test_same_dynamics_but_different_observation_clock(self):
        p=Path(__file__).parent/'results'/'one-to-two-massive-donor-phase-width-remap-2026-11-29.json'
        r=json.loads(p.read_bytes())['cases']
        self.assertEqual([a['mass_ratio'] for a in r],[.5,.9])
        for a in r:
            self.assertTrue(a['exact_endpoint_bitwise_match'])
            self.assertAlmostEqual(a['width_ratio'],1-a['mass_ratio']**2)
            for z in a['clocks']:
                self.assertAlmostEqual(z['actual_massive_tGamma'],z['reference_massless_clock']*a['width_ratio'])
        self.assertTrue(18<r[0]['clocks'][0]['ratio_to_massless']<20)
        early,late=r[1]['clocks']
        self.assertGreater(late['cold_N_q003'],early['cold_N_q003'])
