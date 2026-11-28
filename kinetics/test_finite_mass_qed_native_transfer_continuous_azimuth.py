import unittest
import numpy as np

from finite_mass_qed_native_transfer_continuous_azimuth import integrated_average,moments


class TestContinuousAzimuth(unittest.TestCase):
    def test_zero_and_equal_slopes(self):
        self.assertEqual(moments(0.,0.),(1.,0.,.5))
        grid=np.cos((np.arange(256)+.5)*2*np.pi/512)
        for r,s in ((.67,.67),(.67,-.67),(0.,-.2),(1e-17,-1e-17),(.53,.53+1e-13)):
            for a,b,d in ((0.,0.,0.),(1.,-2.,1.),(1.,0.,0.),(.5,1.,.5)):
                y=np.mean((a+b*grid+d*grid**2)/((1+r*grid)**2*(1+s*grid)**2))
                v=integrated_average(a,b,d,r,s)
                self.assertAlmostEqual(float(v),float(y),delta=5e-14*max(y,1.))

    def test_positive_random_quadratics_across_actual_envelope(self):
        rng=np.random.default_rng(441319)
        a,b,z=rng.uniform(-1.,1.,(3,1200))
        r,s=rng.uniform(-.67061,.67061,(2,1200))
        s[:80]=r[:80]
        s[80:160]=-r[80:160]
        grid=np.cos((np.arange(256)+.5)*2*np.pi/512)
        numer=(a[:,None]+b[:,None]*grid)**2+z[:,None]**2
        ref=np.mean(numer/((1+r[:,None]*grid)**2*(1+s[:,None]*grid)**2),axis=1)
        v=integrated_average(a*a+z*z,2*a*b,b*b,r,s)
        self.assertLess(np.max(abs(v/ref-1.)),4e-14)

    def test_refuse_invalid_slopes(self):
        with self.assertRaisesRegex(ValueError,'below one'):
            moments(1.,0.)


if __name__=='__main__':
    unittest.main()
