from pathlib import Path
import json
import unittest


class QuietClock(unittest.TestCase):
    def test_later_amplification_uses_full_stimulation_in_same_geometry(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-quiet-2026-11-28.json'
        trials=json.loads(p.read_bytes())['clock_comparison']
        self.assertEqual([v['steps'] for v in trials],[4000,8000])
        for v in trials:
            a,b=v['values']
            self.assertEqual([a['tGamma'],b['tGamma']],[.01,.02])
            self.assertLess(a['full_to_quiet_number'],1.2)
            self.assertGreater(b['full_to_quiet_number'],25.)
            self.assertGreater(b['full_to_quiet_cold_number'],600.)
