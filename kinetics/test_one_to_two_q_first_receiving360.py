import json
from pathlib import Path
import unittest


class Finer360(unittest.TestCase):
    def test_refinement_effect_separated_from_timestep(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-receiving-finer-2026-11-29.json'
        r=json.loads(p.read_bytes())
        self.assertEqual(r['tested_receiving_shells'],360)
        self.assertTrue(.09<r['relative_generated_change_from_240']<.092)
        self.assertLess(r['relative_number_timestep_change'],1e-6)
        self.assertEqual([x['step_count'] for x in r['clocks']],[8000,16000])
