import json
from pathlib import Path
import unittest


class FixedGridCross(unittest.TestCase):
    def test_matched_ladder_separates_nodes_from_receivers(self):
        path=Path(__file__).parent/'results'/'one-to-two-q-first-receiving-fixed-2026-11-29.json'
        r=json.loads(path.read_bytes())
        self.assertEqual(r['tested_receiving_shells'],150)
        self.assertLess(r['relative_number_timestep_change'],2.1e-6)
        self.assertLess(abs(r['relative_change_from_adaptive_nodes_at_fixed_150']),.002)
        self.assertLess(r['relative_change_from_240_to_150_at_fixed_nodes'],-.34)
