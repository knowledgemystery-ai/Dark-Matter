import json
from pathlib import Path
import unittest


class TaperedFlow(unittest.TestCase):
    def test_matched_time_pair_and_receiver_difference(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-refined-taper-2026-11-29.json'
        r=json.loads(p.read_bytes())
        self.assertEqual(r['receiving_shells'],285)
        self.assertEqual([x['step_count'] for x in r['records']],[8000,16000])
        self.assertLess(r['relative_timestep_change'],5e-7)
        self.assertTrue(.12<r['relative_difference_from_adapted_G240']<.13)
        self.assertTrue(all(x['gross_energy_limited']==0 for x in r['records']))
