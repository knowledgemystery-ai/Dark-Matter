"""Local archive algebra controls; no kinetic or EOS table validation."""
import math
import unittest
from decimal import Decimal, localcontext

import numpy as np
from conditional_relic_normalization_reference import archives, proxy


class SyntheticEOS:
    def __init__(self,s0):
        self.s0=s0

    def state(self,T):
        return None,None,self.s0,None


def row(y=(1e-6,2e-6),delta=0.,t0=.05,tf=.012):
    return dict(final_counts_div_initial_visible_entropy=y,
                initial_visible_T_GeV=t0,final_visible_temperature_GeV=tf,
                visible_bath_feedback=dict(visible_comoving_entropy_change=delta))


def evaluate(s0=3.,factor=2.75e8,reference=.12,**kwargs):
    return archives(SyntheticEOS(s0),[("control",row(**kwargs))],factor,reference)[0]


class RelicNormalizationTests(unittest.TestCase):
    def test_near_cancellation(self):
        for s0 in (3.,10.,.3,1e-100,1e100):
            with self.subTest(s0=s0),localcontext() as ctx:
                ctx.prec=100
                delta=math.nextafter(-s0,0.)
                expected=float((Decimal.from_float(s0)+Decimal.from_float(delta))/Decimal.from_float(s0))
                result=evaluate(s0=s0,delta=delta)
                self.assertLessEqual(abs(result["visible_entropy_ratio"]/expected-1),2e-15)
                self.assertLessEqual(abs(result["yield_per_retained_species"][1]/(2e-6/expected)-1),2e-15)

    def test_zero_stable_yield(self):
        result=evaluate(y=(1e-6,0.))
        self.assertEqual(result["stable_proxy_over_Planck"],0.)
        self.assertEqual(result["stable_depletion_fraction_if_no_extra_dilution"],0.)
        self.assertEqual(result["conditional_Omega_h2"][1],0.)

    def test_below_reference(self):
        self.assertEqual(evaluate(y=(0.,1e-10))["stable_depletion_fraction_if_no_extra_dilution"],0.)

    def test_above_reference(self):
        result=evaluate()
        v=result["conditional_Omega_h2"][1]
        self.assertAlmostEqual(result["stable_depletion_fraction_if_no_extra_dilution"],1-.12/v)

    def test_near_reference(self):
        v=proxy((0.,1.),1.)[1]
        ref=math.nextafter(v,0.)
        result=evaluate(y=(0.,1.),factor=1.,reference=ref)
        self.assertEqual(result["stable_depletion_fraction_if_no_extra_dilution"],(v-ref)/v)

    def test_invalid_entropy(self):
        for s0,delta in [(3.,-3.),(3.,-4.),(3.,float('nan')),(3.,float('inf')),
                         (0.,0.),(-1.,0.),(float('nan'),0.),(float('inf'),0.)]:
            with self.subTest(s0=s0,delta=delta),self.assertRaises(ValueError):
                evaluate(s0=s0,delta=delta)

    def test_invalid_yields(self):
        for y in [(1.,-1.),(-1.,1.),(0.,float('nan')),(1.,float('inf')),(1.,),(1.,2.,3.)]:
            with self.subTest(y=y),self.assertRaises(ValueError):
                evaluate(y=y)

    def test_invalid_proxy(self):
        for y,factor in [((1.,),1.),((1.,-1.),1.),((1.,float('nan')),1.),((1.,2.),0.),
                         ((1.,2.),-1.),((1.,2.),float('nan')),((1.,2.),float('inf'))]:
            with self.subTest(y=y,factor=factor),self.assertRaises(ValueError):
                proxy(y,factor)

    def test_invalid_reference(self):
        for reference in [0.,-1.,float('nan'),float('inf')]:
            with self.subTest(reference=reference),self.assertRaises(ValueError):
                evaluate(reference=reference)

    def test_invalid_temperature(self):
        for args in [dict(t0=0.),dict(t0=float('nan')),dict(tf=-1.),dict(tf=float('inf'))]:
            with self.subTest(args=args),self.assertRaises(ValueError):
                evaluate(**args)

    def test_unresolved_proxy(self):
        for y,factor in [((1e308,1e308),1e308),((1.,1.),np.nextafter(0.,1.))]:
            with self.subTest(y=y,factor=factor),self.assertRaises(ArithmeticError):
                proxy(y,factor)

    def test_regular_entropy_controls(self):
        for s0 in (3.,10.,.3):
            for fraction in (-.49,-.01,0.,.01,1.,100.):
                with self.subTest(s0=s0,fraction=fraction):
                    delta=s0*fraction
                    r=evaluate(s0=s0,delta=delta)
                    self.assertEqual(r["visible_entropy_ratio"],1+delta/s0)
                    self.assertEqual(r["yield_per_retained_species"][1],2e-6/(1+delta/s0))


if __name__=='__main__':
    unittest.main()
