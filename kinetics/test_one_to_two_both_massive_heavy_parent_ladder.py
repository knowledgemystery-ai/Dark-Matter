import json
from pathlib import Path
import unittest

from one_to_two_both_massive_heavy_parent_ladder_receipt import run


class HeavyParentLadderTest(unittest.TestCase):
    def test_parent_basis_and_signed_cut(self):
        p=Path(__file__).parent/'results'
        r=run(p/'both-massive-heavy-parent-ladder-2026-11-29',p)
        self.assertEqual(r,json.loads((p/'one-to-two-both-massive-heavy-parent-ladder-2026-11-29.json').read_bytes()))
        for m in r['cases']:
            for a in m['cases']:
                self.assertLess(abs(a['late_net_count_relative_to_216']),6e-6)
                self.assertGreater(min(a['at_0015_projected_direct_total']),0)
                p,q,z=a['late_projected_direct_total']
                self.assertLess(max(p,q),0)
                self.assertGreater(z,0)
