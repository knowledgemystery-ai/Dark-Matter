import json
from pathlib import Path
import unittest

from early_pole_native_d8_middle_first_q import Q,difference,old_means,older_rows

D=Path(__file__).parent/'results'


class TestMiddleFirstMomentum(unittest.TestCase):
    def test_two_older_complete_matched_geometries(self):
        R=older_rows(D,1)
        self.assertEqual(list(map(len,R)),[10,24])
        a=[old_means(D,l,r) for l,r in zip((2,4),R,strict=True)]
        for measure in (0,1):
            for p in (0,1):
                self.assertGreater(difference(a[1][measure][p],a[0][measure][p])[0],0)

    def test_direct_means_and_interval_hull_consistency(self):
        k=json.loads((D/'early-pole-native-d8-middle-first-q-2026-11-28.json').read_bytes())
        self.assertEqual(k['q'],Q)
        self.assertEqual(len(k['by_mesh']),2)
        for i,bundle in enumerate(k['both_mesh_hull']):
            for j,d in enumerate(bundle):
                self.assertTrue(Q[0]<d['D8'][0]<=d['D8'][1]<Q[1])
                self.assertLess(d['D8'][1]-d['D8'][0],2e-16)
                for m in k['by_mesh']:
                    for a,r in d.items():
                        b=m[i][j][a]
                        self.assertLessEqual(r[0],b[0])
                        self.assertGreaterEqual(r[1],b[1])


if __name__=='__main__':
    unittest.main()
