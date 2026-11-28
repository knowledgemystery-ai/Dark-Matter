from fractions import Fraction
import json
from pathlib import Path
import unittest

import numpy as np

from finite_mass_qed_native_transfer_azimuth_bound import RBAR
from finite_mass_qed_native_transfer_quadratic_azimuth_bound import run,tightened

D=Path(__file__).parent/'results'


class TestQuadraticEnvelope(unittest.TestCase):
    def test_proved_orders(self):
        t=Fraction(3,100000)
        self.assertGreater(tightened(26),t)
        self.assertLess(tightened(28),t/5)
        self.assertLess(tightened(34),Fraction('0.000000034'))

    def test_exact_native_canaries(self):
        old=json.loads((D/'native-fine-transfer-quadratic-azimuth-bound-2026-11-28.json').read_bytes())
        self.assertEqual(old,json.loads(json.dumps(run(D))))

    def test_locally_nonnegative_degree_two_numerator(self):
        for r,s in ((float(RBAR),float(RBAR)), (float(RBAR),-.4)):
            def avg(n):
                v=np.cos((np.arange(n)+.5)*2*np.pi/n)
                return np.mean((1.-v)**2/((1+r*v)*(1+s*v))**2)
            y=avg(4096)
            for n in (18,24,26,28,34):
                self.assertLess(abs(avg(n)/y-1),float(tightened(n)))


if __name__=='__main__':
    unittest.main()
