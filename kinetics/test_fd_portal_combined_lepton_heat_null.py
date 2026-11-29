import json
from pathlib import Path
import unittest


class CombinedFlavorTraffic(unittest.TestCase):
    def test_sum_heat_zero_even_when_many_flavors_carry_heat(self):
        p=Path(__file__).parent/'results'/'fd-portal-combined-lepton-heat-null-2026-11-29.json'
        a=json.loads(p.read_bytes())
        for r in a['rows']:
            self.assertLess(abs(r['independently_checked_heat_zero_relative']),1e-10)
            self.assertGreater(r['total_entropy'],0)
            self.assertAlmostEqual(r['total_entropy']/r['chemical_entropy_supplied'],1.,places=8)
            self.assertTrue(min(r['net_heat'])<0<max(r['net_heat']))
        self.assertGreater(a['rows'][-2]['across_flavor_signed_heat_fraction'],.5)
        self.assertLess(a['rows'][0]['across_flavor_signed_heat_fraction'],.04)
