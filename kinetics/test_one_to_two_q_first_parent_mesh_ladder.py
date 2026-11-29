import json
from pathlib import Path
import unittest


class ParentLadder(unittest.TestCase):
    def test_three_meshes_do_not_establish_asymptotic_order(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-parent-mesh-ladder-2026-11-29.json'
        r=json.loads(p.read_bytes())
        self.assertLess(r['late_time_refinement'],8e-7)
        v=r['paired_number_ladder'][-1]
        self.assertTrue(v['N96']>v['N144']>v['N216'])
        self.assertGreater(abs(v['relative_144_to_216_change']),2*abs(v['relative_96_to_144_change']))
        self.assertTrue(.01<v['N96']/v['N216']-1<.013)
        for j in r['cases']:
            self.assertLess(max(j['ledger_abs']),1e-13)
