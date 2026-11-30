"""Conditional massless-partner hat moment controls on represented inputs."""
import unittest
import numpy as np
import mpmath as mp
from early_pole_paired_nodal_energy_reference import NodalDriver


class NodalLower(unittest.TestCase):
    def test_conditional_positive_hat_moments(self):
        d=NodalDriver(1,4,7.65175e-8)
        for x,m in ((.005,np.nextafter(.005,0.)),(1.,np.nextafter(1.,0.)),(.005,.00499999),(.05,.049999999999)):
            for p in (.001,.01,1.,25.):
                with self.subTest(x=x,m=m,p=p), mp.workdps(100):
                    d.p=np.array([p]);E=float(np.hypot(p,m));D=float((x*x-m*m)/2)
                    self.assertGreater(D,0.)
                    span=float(2*p*D/(m*m))
                    # Conditional geometry oracle: isolate endpoint subtraction
                    # from the independent problem of resolving D at threshold.
                    lo=mp.mpf(D)/(mp.mpf(E)+mp.mpf(p));w=mp.mpf(span);hi=lo+w
                    d.nodes=np.unique(np.array([0.,float(lo/2),float(lo*2),float((lo+hi)/2),float(2*hi)]))
                    self.assertGreater(mp.mpf(float(d.nodes[-1])),hi)
                    _,q=d.geometric(float(x),float(m));q=q[0]
                    self.assertGreaterEqual(float(np.min(q)),0.)
                    self.assertLessEqual(abs(mp.mpf(float(q.sum()))/w-1),mp.mpf('2e-12'))
                    self.assertLessEqual(abs(mp.mpf(float(q@d.nodes))/(w*(lo+w/2))-1),mp.mpf('2e-12'))

    def test_static_default_grid(self):
        d=NodalDriver(65,90,7.65175e-8)
        self.assertLess(d.matrix_check()['empty_daughter_seed_relative_error_max'],.002)

    def test_closed_channel(self):
        d=NodalDriver(5,8,7.65175e-8)
        _,q=d.geometric(.005,.005)
        self.assertFalse(q.any())


if __name__=='__main__':
    unittest.main()
