"""Cross-check exact staged figures against independent archived slices."""
from fractions import Fraction as F
import json
import math
from pathlib import Path
import unittest

from early_pole_native_d8_exact_affine_halfplanes import close


def read(name):
    return json.loads((Path(__file__).parent/'results'/f'early-pole-native-d8-{name}-2026-11-28.json').read_bytes())


class AffineArchive(unittest.TestCase):
    def test_exact_constraints_and_independent_slices(self):
        x=read('affine-profile-region')
        r=read('three-band-ramp')
        o=read('three-aperture-corridor')
        self.assertEqual(x['held_n'],r['held_n'])
        self.assertEqual(x['held_n'],o['held_n'])
        self.assertEqual(len(x['exact_inequalities']),33)
        for c,p,q in zip(x['observed_affine_region_closures'],r['strict_ramp_windows'],o['corridors'],strict=True):
            self.assertEqual(c['moment_indices'],p['moment_indices'])
            self.assertEqual(c['moment_indices'],q['moment_indices'])
            self.assertEqual(c['strict_s_at_unit_u'],p['interval'])
            # Prior constant calculation boxed mesh totals, not each panel before summing.
            for u,n in zip(c['strict_u_at_zero_s'],q['strict_open_interval'],strict=True):
                self.assertLessEqual(abs(u*x['held_n']-n), 128*math.ulp(n))
            rows=[(l,F(row['a']),F(row['b']),F(row['c']))
                  for row in x['exact_inequalities'] if (l:=row['label']).get('moment',0) in c['moment_indices']]
            self.assertEqual(close(rows),{k:v for k,v in c.items() if k!='moment_indices'})
            self.assertEqual(len(c['closure_vertices']),4)
            u=F(min(c['closure_vertices'],key=lambda d:F(d['u']))['u'])
            s=F(max(c['closure_vertices'],key=lambda d:F(d['s']))['s'])
            self.assertTrue(any(a*u+b*s+k<0 for _,a,b,k in rows))


if __name__=='__main__':
    unittest.main()
