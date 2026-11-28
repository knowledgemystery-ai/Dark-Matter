import json
from pathlib import Path
import unittest


class QFirstFiniteFlow(unittest.TestCase):
    def test_two_independent_finite_geometries_retain_early_result(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-flow-2026-11-28.json'
        r=json.loads(p.read_bytes())
        self.assertEqual((r['xi'],r['tGamma']),(.99,.01))
        a,b,c=r['comparisons']
        self.assertEqual([x['sampled_events'] for x in (a,b,c)],[11328,45598,102363])
        for z in (a,b,c):
            self.assertLess(z['relative_time_spread'],3.5e-7)
            self.assertLess(z['fraction_of_global120'],.021)
            self.assertEqual([t['relative_gross_energy_limited'] for t in z['clocks']],[0.,0.])
        for z in (b,c):
            self.assertLess(abs(z['fraction_of_split240']-1.),4e-5)
