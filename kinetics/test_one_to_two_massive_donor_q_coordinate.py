import json
from pathlib import Path
import unittest


class MassiveDonorCoordinate(unittest.TestCase):
    def test_two_geometry_checks_and_massless_source(self):
        p=Path(__file__).parent/'results'/'one-to-two-massive-donor-q-coordinate-2026-11-29.json'
        r=json.loads(p.read_bytes())['cases']
        self.assertAlmostEqual(r[0]['seeded']['direct_q_E']/3.8212214007435924e-7,1.,places=10)
        for y in r:
            self.assertGreater(y['empty']['direct_q_E'],y['seeded']['direct_q_E'])
            self.assertLess(abs(y['seeded']['relative_difference']),1e-11)
        self.assertGreater(r[-1]['seeded']['direct_q_E']/r[0]['seeded']['direct_q_E'],1000.)
