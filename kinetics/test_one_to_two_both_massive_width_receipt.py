import json
from pathlib import Path
import unittest

from one_to_two_both_massive_width_receipt import run
from one_to_two_both_massive_width_clock import width


class BothMassiveFiniteWidth(unittest.TestCase):
    def test_two_clocks_relative_to_zero_scalar(self):
        p=Path(__file__).parent/'results'
        x=run(p/'both-massive-width-replay-2026-11-29')
        self.assertEqual(x,json.loads((p/'one-to-two-both-massive-width-clocks-2026-11-29.json').read_bytes()))
        self.assertEqual(width(0,1),1)
        self.assertEqual(width(0,-1),1)
        self.assertTrue(.64<width(.05,-1)<width(.05,1)<.88)
        for a in x['cases']:
            for row in a['replays']:
                for c in row['cases']:
                    late=c['clocks'][-1]
                    self.assertTrue(late['t_actual']<.0196)
                    self.assertLess(late['ratio_than_zero_scalar_same_coupling'],.05)
                    self.assertGreater(late['cold_rate_per_own_width'],0)
