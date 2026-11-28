import json
from pathlib import Path
import unittest


class LaterFiniteResponse(unittest.TestCase):
    def test_later_growth_reproduces_between_geometries(self):
        p=Path(__file__).parent/'results'/'one-to-two-two-geometry-late-2026-11-28.json'
        a=json.loads(p.read_bytes())
        self.assertLess(abs(a['between_geometry_ratio']-1),5e-4)
        for r in a['results']:
            self.assertGreater(r['ratio_to_earlier'],50)
            self.assertLess(r['relative_clock_change'],2e-6)
            self.assertGreater(r['records'][-1]['cold_mean_shell_fraction'],.96)
