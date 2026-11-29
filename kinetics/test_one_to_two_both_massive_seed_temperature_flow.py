import json
from pathlib import Path
import unittest

from one_to_two_both_massive_seed_temperature_receipt import run


class ColderSeedFlow(unittest.TestCase):
    def test_colder_initial_event_vs_late_cold_rate(self):
        p=Path(__file__).parent/'results'
        x=run(p/'both-massive-seed-temperature-flow-2026-11-29',p)
        self.assertEqual(x,json.loads((p/'one-to-two-both-massive-seed-temperature-flow-2026-11-29.json').read_bytes()))
        for s in x['temperatures']:
            for m in s['cases']:
                for r in m['rows']:
                    self.assertGreater(r['seed']['positive_event_count'],0)
                    d=r['clocks'][-1]
                    self.assertGreater(d['rates']['net_cold'],0)
                    self.assertLess(d['rates']['induced_cold'],0)
                    self.assertLess(d['cold_N_q003'],7e-8)
                    self.assertLess(r['late_N_relative_to_99'],.10)
