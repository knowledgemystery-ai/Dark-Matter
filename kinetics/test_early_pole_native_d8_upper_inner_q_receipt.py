from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from early_pole_native_d8_upper_inner_q_receipt import run


class InnerQReceipt(unittest.TestCase):
    def test_original_byte_bound_evidence_recloses(self):
        p=Path(__file__).parent/'results'
        t='2026-11-28'
        z=run(p/f'early-pole-native-d8-upper-inner-q-canary-plan-{t}.json',p/f'd8-upper-inner-q-canary-nodes-{t}')
        self.assertEqual(z,json.loads((p/f'early-pole-native-d8-upper-inner-q-canary-{t}.json').read_bytes()))
        self.assertTrue(z['accepted'])
        self.assertTrue(7.999999<z['width_reduction']<8.000001)
        x,y=z['points']
        self.assertGreater(F(x['exact_signed_bounds'][0]),0)
        self.assertLess(F(y['exact_signed_bounds'][1]),0)


if __name__=='__main__':
    unittest.main()
