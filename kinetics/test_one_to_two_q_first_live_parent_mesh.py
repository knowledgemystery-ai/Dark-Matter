import json
from pathlib import Path
import unittest


class Mesh144(unittest.TestCase):
    def test_parent_mesh_effect_separated_from_clock(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-parent-mesh-2026-11-29.json'
        r=json.loads(p.read_bytes())
        self.assertEqual(r['parent_shells'],144)
        self.assertLess(r['late_timestep_change'],1e-6)
        for x in r['cases']:
            a,b=x['obs']
            self.assertLess(abs(a['relative_difference_from_closed_216']),1e-6)
            self.assertTrue(.009<b['relative_difference_from_closed_216']<.01)
            self.assertLess(max(x['terminal_absolute_budget_errors']),5e-14)
