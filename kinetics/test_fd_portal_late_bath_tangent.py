from unittest import TestCase

import numpy as np

from fd_portal_late_bath_tangent import linear_thermodynamic_state


class TestBathTangent(TestCase):
    def test_thermal_inversion_and_equal_radiation_transfer(self):
        x=.6
        T=np.exp(-x)
        c=1.3
        rho=c*T**4
        cv=4*c*T**3
        ds=-2e-6
        dt,U,dh,frac=linear_thermodynamic_state(x,T,cv,rho,ds,-T*ds)
        self.assertEqual(dh,0.)
        self.assertAlmostEqual(float(dt/T),float(frac),places=18)
        self.assertAlmostEqual(float(cv*dt*np.exp(3*x)),float(U),places=18)
        S=(4/3)*c*T**3
        exact=T*((S+ds*np.exp(-3*x))/S)**(1/3)-T
        self.assertLess(abs(exact/dt-1),1e-6)

    def test_density_response_has_the_half_friedmann_factor(self):
        x=.3; T=.012; cv=1e-5; rho=1e-7
        _,_,dh,_=linear_thermodynamic_state(x,T,cv,rho,0.,2e-12)
        ratio=2e-12/(np.exp(3*x)*rho)
        self.assertAlmostEqual(float(dh),float(ratio/2),places=17)
        exact=np.expm1(.5*np.log1p(ratio))
        self.assertLess(abs(dh/exact-1),3e-6)
