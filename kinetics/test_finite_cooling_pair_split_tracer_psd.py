"""Synthetic split-tracer PSD admission; no native CLASS solver claim."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy.interpolate import CubicSpline
from test_finite_cooling_pair_split_tracer_background import Fixture, load


def cases():
    q=np.array([.01,.1,1.,2.]);f=np.array([4.,2.,1.,.5])
    base=[np.c_[q,m*f] for m in (4.,3.,1.)]
    yield 'canonical',True,base
    for scale in (1e-150,1e-12,1.,1e12,1e150):
        yield f'scale_{scale}',True,[np.c_[q,m*f*scale] for m in (4.,3.,1.)]
    for seed in range(8):
        r=np.random.default_rng(seed);Q=np.sort(r.uniform(.01,3.,8));F=r.uniform(.01,2.,8)
        yield f'valid_random_{seed}',True,[np.c_[Q,m*F] for m in (4.,3.,1.)]
    Q=np.array([0.,.1,1.,2.])
    yield 'zero_q',True,[np.c_[Q,m*f] for m in (4.,3.,1.)]
    yield 'unequal_grids_zero_extension',True,[np.c_[[0.,1.,2.,3.],[0.,1.,1.,0.]],np.c_[[0.,1.,2.,3.],[0.,1.,1.,0.]],np.c_[[1.,2.],[0.,0.]]]
    for name,arr in [('bad_moment',np.c_[q,2*f]),('near_gate_fail',np.c_[q,(1+1e-6)*f]),
                     ('negative_f',np.c_[q,-f]),('nan_f',np.c_[q,[4,np.nan,1,.5]]),
                     ('inf_f',np.c_[q,[4,np.inf,1,.5]]),('negative_q',np.c_[[-1.,.1,1.,2.],f]),
                     ('repeat_q',np.c_[[.01,.1,.1,2.],f]),('reverse_q',np.c_[q[::-1],f]),
                     ('nan_q',np.c_[[.01,.1,np.nan,2.],f]),('one_row',np.c_[q[:1],f[:1]]),
                     ('three_cols',np.c_[q,f,f]),('one_col',q[:,None])]:
        yield name,False,[base[0],base[1],arr]
    yield 'negative_all',False,[np.c_[q,-m*f] for m in (4.,3.,1.)]
    yield 'negative_q_all',False,[np.c_[[-2.,-1.,.1,2.],m*f] for m in (4.,3.,1.)]
    yield 'zero_joined',False,[np.c_[q,0*f] for _ in range(3)]
    yield 'overflow_weight',False,[np.c_[q*1e60,m*f] for m in (4.,3.,1.)]
    yield 'overflow_integral',False,[np.c_[q*1e10,m*f*1e300] for m in (4.,3.,1.)]
    yield 'underflow_norm',False,[np.c_[q*1e-80,m*f*1e-100] for m in (4.,3.,1.)]


class PSDAdmission(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ns=load(Path(__file__).with_name('finite_cooling_pair_split_tracer_reference.py'))

    def setUp(self):
        d=tempfile.TemporaryDirectory();self.addCleanup(d.cleanup)
        self.f=Fixture(Path(d.name))
        self.f.write(self.f.header(self.f.labels),self.f.data)

    def write(self,data):
        for path,arr in zip(self.f.psd,data):np.savetxt(path,arr)

    def test_adverse_psd(self):
        for name,valid,data in cases():
            if valid:continue
            with self.subTest(name=name):
                self.write(data)
                with self.assertRaises(ValueError):self.f.audit(self.ns)

    def test_valid_psd_retains_moment_arithmetic_and_transfer(self):
        baseline=None
        for name,valid,data in cases():
            if not valid:continue
            with self.subTest(name=name):
                self.write(data);receipt=self.f.audit(self.ns)
                A=[np.loadtxt(p).T for p in self.f.psd]
                x=np.unique(np.concatenate([a[0] for a in A]))
                d=np.array([np.nan_to_num(CubicSpline(q,F,extrapolate=False)(x),nan=0.) for q,F in A])
                expected=[float(np.trapezoid(x**(q+2)*abs(d[0]-d[1]-d[2]),x)/np.trapezoid(x**(q+2)*d[0],x)) for q in (0,1,2,4)]
                self.assertEqual(receipt['dense_input_moment_weighted_L1_errors'],expected)
                self.assertLess(max(expected),2e-7)
                if baseline is None:baseline=receipt['rows']
                self.assertEqual(receipt['rows'],baseline)
                json.dumps(receipt,allow_nan=False)


if __name__=='__main__':unittest.main()
