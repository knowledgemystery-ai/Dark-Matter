import json
from pathlib import Path
import unittest

from one_to_two_both_massive_shape_envelope import run


class DualShapeEnvelopeTest(unittest.TestCase):
    def test_positive_and_negative_cold_bounds_are_disjoint(self):
        p=Path(__file__).parent/'results'
        r=run(p,p/'both-massive-fixed-flow-2026-11-29')
        self.assertEqual(r,json.loads((p/'one-to-two-both-massive-shape-envelope-2026-11-29.json').read_bytes()))
        a,b=r['finite']
        self.assertLess(a['cold_q003_absolute_change_interval'][1],0)
        self.assertGreater(b['cold_q003_absolute_change_interval'][0],0)
        self.assertLess(r['late_cold_large_to_massless_absolute_interval'][1],4e-6)
        self.assertGreater(r['lower_bound_on_normalized_W1_large_vs_either_light'],.22)
