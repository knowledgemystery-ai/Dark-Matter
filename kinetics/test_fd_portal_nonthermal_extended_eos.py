from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
import numpy as np

from fd_portal_nonthermal_extended_eos import ExtendedEOS,recover_with_safe_bracket


class TestLowEOS(TestCase):
    def test_continuous_values_derivatives_and_no_extrapolation(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/'synthetic_eos.dat'
            knots=np.r_[.008397,.008817,.00925767,np.geomspace(.00972,1.071,49)]
            gs=10.75+knots*.02
            np.savetxt(p,np.stack((knots,gs,gs),axis=1))
            e=ExtendedEOS(p)
            for T in (.00925767,.0107,.047669):
                self.assertEqual(e.state(T),e.original.state(T))
            for T in (.0085,.0088,.0092):
                rho,pres,entropy,cv=e.state(T)
                d=1e-9
                up=e.state(T+d)
                dn=e.state(T-d)
                self.assertAlmostEqual((up[1]-dn[1])/(2*d)/entropy,1.,places=7)
                self.assertAlmostEqual((up[0]-dn[0])/(2*d)/cv,1.,places=7)
                self.assertAlmostEqual(rho,T*entropy-pres,places=18)
                a=T*1.00004
                self.assertAlmostEqual(recover_with_safe_bracket(e,a,entropy-e.state(a)[2]),T,places=13)
            left=np.array(e.state(e.join*(1-1e-10)))
            old=np.array(e.state(e.join))
            np.testing.assert_allclose(left,old,rtol=8e-10,atol=0)
            with self.assertRaises(ValueError):
                e.state(.008)
            with self.assertRaises(ValueError):
                recover_with_safe_bracket(e,.0085,-e.state(.0085)[2])
