import json
from pathlib import Path
import unittest

from one_to_two_massive_yukawa_early_receipt import run


class EarlyCrossover(unittest.TestCase):
    def test_read_all_clocks(self):
        p=Path(__file__).parent/'results'
        a=run(p)
        self.assertEqual(a,json.loads((p/'one-to-two-massive-yukawa-early-cross-2026-11-29.json').read_bytes()))
        self.assertEqual(a['two_chart_sampled_envelope'],[.000105,.000115])
        for v in a['rows'].values():
            for r in v:
                self.assertLess(r['earlier']['ratio'],1)
                self.assertGreater(r['later']['ratio'],1)
