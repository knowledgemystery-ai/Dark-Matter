from fractions import Fraction
import json
from pathlib import Path
import unittest

import numpy as np

from finite_mass_qed_native_transfer_azimuth_bound import DEGREE,RBAR,TARGET,envelope,run

D=Path(__file__).parent/'results'


class TestAzimuthEnvelope(unittest.TestCase):
    def test_gate_crossing(self):
        rule=list(range(18,50,2))
        b=[envelope(n) for n in rule]
        self.assertTrue(all(u>v>0. for u,v in zip(b[:-1],b[1:],strict=True)))
        self.assertTrue(envelope(32)>TARGET>envelope(34))
        self.assertTrue(envelope(34)<Fraction('0.000005914'))

    def test_invalid_alias_overlap(self):
        for n in (0,16,17,19,34.):
            with self.assertRaises(ValueError):
                envelope(n)

    def test_positive_high_harmonic_fixture(self):
        def mean(n,r,s,shift):
            t=(np.arange(n)+.5)*(2*np.pi/n)
            z=np.cos(t)
            N=np.cos(DEGREE*t)
            return np.mean((1+shift*N)/((1+r*z)*(1+s*z))**2)
        for r,s in ((float(RBAR),float(RBAR)), (.51,.638)):
            for direction in (-1.,1.):
                full=mean(4096,r,s,direction)
                for n in (18,24,30,34):
                    self.assertLess(abs(mean(n,r,s,direction)/full-1),float(envelope(n)))

    def test_exact_pole_receipt(self):
        b=run(D)
        old=json.loads((D/'native-fine-transfer-azimuth-alias-bound-2026-11-28.json').read_bytes())
        self.assertEqual(old,json.loads(json.dumps(b)))
        self.assertEqual(b['first_recorded_order_below_3e_minus_5'],34)


if __name__=='__main__':
    unittest.main()
