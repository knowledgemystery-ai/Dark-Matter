import json
from pathlib import Path
import unittest

from one_to_two_both_massive_fixed_event_receipt import run


class DualMassFrozenLadder(unittest.TestCase):
    def test_receive_and_regenerate_are_separate(self):
        p=Path(__file__).parent/'results'
        r=run(p/'both-massive-fixed-event-g360-2026-11-29',p/'one-to-two-both-massive-fixed-flow-2026-11-29.json',
              p/'one-to-two-both-massive-receiver-ladder-2026-11-29.json')
        self.assertEqual(r,json.loads((p/'one-to-two-both-massive-fixed-event-g360-2026-11-29.json').read_bytes()))
        a,b=r['cases']
        for i in (0,1):
            x,y=a['cases'][i],b['cases'][i]
            self.assertGreater(x['receiver_effect_relative']['N'],.038)
            self.assertLess(abs(x['regenerated_on_same_receiver_relative']['N']),.0001)
            self.assertLess(abs(y['receiver_effect_relative']['N']),.0005)
            self.assertGreater(y['regenerated_on_same_receiver_relative']['cold_N_q003'],.008)
            for z,sign in ((x,-1),(y,1)):
                u,v=z['clocks']
                self.assertGreater(sign*(v['cold_N_q003']-u['cold_N_q003']),0)
                self.assertGreater(sign*v['direct_cold_rate_q003'],0)
