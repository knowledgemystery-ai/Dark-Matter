"""Represented-input near-threshold controls, distinct from interval width."""
import math
import unittest
from decimal import Decimal, localcontext
from early_pole_decay_mode_clock_reference import intervals, kernel


class ThresholdTests(unittest.TestCase):
    def test_exact_binary64_threshold_ladder(self):
        M=.005
        p=4.1e-6
        with localcontext() as c:
            c.prec=100
            MD=Decimal.from_float(M)
            for b in (0.,.0001,.001,.002,.0025,.003,.0049):
                m=M-b
                ladder={0:m}
                for i in range(1,9):
                    ladder[-i]=math.nextafter(ladder[-i+1],-math.inf)
                    ladder[i]=math.nextafter(ladder[i-1],math.inf)
                for k,m in sorted(ladder.items()):
                    with self.subTest(b=b,steps=k):
                        md,bd=map(Decimal.from_float,(m,b))
                        margin=MD-md-bd
                        z=intervals(M,m,b,p)
                        self.assertEqual(z is not None,margin>0)
                        if margin>0:
                            D=(margin*(MD+md+bd)*(MD-md+bd)*(MD+md-bd)).sqrt()/2
                            got=Decimal.from_float(z[-1]*M)
                            self.assertLess(abs(got/D-1),Decimal('2e-14'))
                            yuk=2*D/(MD*MD)*(MD+bd-md)*(MD+bd+md)/(MD*MD)
                            q=kernel(M,m,b,p)
                            self.assertGreater(q['seed_over_width'],0.)
                            self.assertLess(abs(Decimal.from_float(q['vacuum_matched_yukawa_width_ratio'])/yuk-1),Decimal('2e-14'))

    def test_exact_equal_and_closed(self):
        self.assertIsNone(intervals(.5,.25,.25,.1))
        self.assertIsNone(intervals(.5,.25,math.nextafter(.25,math.inf),.1))
        self.assertIsNotNone(intervals(.5,.25,math.nextafter(.25,0.),.1))

    def test_massless_scalar_and_partner(self):
        for m,b in ((0.,0.),(0.,.003),(.003,0.)):
            with self.subTest(m=m,b=b):
                z=kernel(.005,m,b,4.1e-6)
                self.assertGreater(z['seed_over_width'],0.)
                self.assertGreater(z['vacuum_matched_yukawa_width_ratio'],0.)


if __name__=='__main__': unittest.main()
