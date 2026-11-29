import json
from pathlib import Path
import unittest

from fd_portal_flavor_entropy_partition import PositivePortal,partition


class FiniteFlavorEntropy(unittest.TestCase):
    def test_positive_partition_at_finite_roots(self):
        p=Path(__file__).parent/'results'/'fd-portal-flavor-entropy-partition-2026-11-29.json'
        data=json.loads(p.read_bytes())
        for s in data['states']:
            self.assertLess(s['roots'][0]['fractions'][0],1e-20)
            for t in s['roots']:
                self.assertTrue(all(a>=0 for a in t['fractions']))
                self.assertAlmostEqual(sum(t['fractions']),1.,places=8)
        s=data['states'][3]
        t=s['roots'][2]
        self.assertAlmostEqual(t['fractions'][1],.04681744,places=7)
        r=partition(s['T'],s['ratio'],t['eta'],True,PositivePortal((13,36,26),tail=65.))
        self.assertAlmostEqual(r['fractions'][2],t['fractions'][2],places=9)
