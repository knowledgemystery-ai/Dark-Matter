from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from fd_portal_entropy_common_calibration_radius import negative,radius


class CalibrationRadius(unittest.TestCase):
    def test_against_the_known_diagonal_crossing(self):
        r=radius((F(-3),F(0),F(-1)),(F(4),F(0),F(3)),F(0))
        l,h=r['interval']
        self.assertTrue(l<F(1,3)<=h and h-l==F(1,2**72))
        self.assertTrue(negative(r['pass_endpoint']))
        self.assertFalse(negative(r['fail_endpoint']))
        with self.assertRaisesRegex(ArithmeticError,'positive-semidefinite'):
            radius((F(-3),F(0),F(-1)),(F(1),F(3),F(1)),F(0))

    def test_exact_observed_cutoffs(self):
        p=Path(__file__).parent/'results'/'fd-portal-entropy-common-calibration-radius-2026-11-28.json'
        a=json.loads(p.read_bytes())
        c=[]
        for r in a['rows']:
            for x in r['calibration_results']:
                y=[tuple(map(F,z['interval'])) for z in x['two_view_certificates']]
                self.assertEqual(tuple(map(F,x['shared_cutoff'])),(min(l for l,_ in y),min(h for _,h in y)))
                self.assertTrue(all(h-l==F(1,2**72) for l,h in y))
                for z in x['two_view_certificates']:
                    p=[tuple(map(F,z[k])) for k in ('pass_endpoint','fail_endpoint','monotone_direction')]
                    self.assertTrue(negative(p[0]) and not negative(p[1]))
                    self.assertTrue(all(p[1][i]-p[0][i]==p[2][i]/2**72 for i in range(3)))
            a0,b0=r['calibration_results']
            self.assertLess(F(b0['shared_cutoff'][1]),F(a0['shared_cutoff'][0]))
            c.append(float(F(b0['shared_cutoff'][0])))
        self.assertGreater(c[1]/c[0],13.4)


if __name__=='__main__':
    unittest.main()
