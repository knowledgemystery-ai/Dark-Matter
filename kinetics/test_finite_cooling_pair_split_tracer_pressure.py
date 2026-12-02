"""Isolated optional EOS pressure-gate regression (synthetic, not CLASS)."""
import json
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np

MP=86e-9


def load_pressure(path):
    source=path.read_text()
    start=source.index('    if eos is not None:\n',source.index('def audit('))
    end=source.index('    return dict(dense_input_moment',start)
    ns=dict(np=np,mp=MP,Background=lambda eos:SimpleNamespace(T0=eos))
    exec(compile('def pressure_branch(A,rows,eos):\n    pressure=None\n'+source[start:end]+'    return pressure\n',str(path),'exec'),ns)
    return ns['pressure_branch']


def moments(A,m0):
    rho=[]; P=[]; S=[]
    for q,f in A:
        E=np.hypot(q,m0)
        rho.append(np.trapezoid(f*q*q*E,q))
        P.append(np.trapezoid(f*q**4/(3*E),q))
        S.append(np.trapezoid(f*q**6/(3*E**3),q))
    return tuple(map(np.asarray,(rho,P,S)))


def fixture(m0=1e5,z=0,scale=1.,cold_delta=.8,hot_delta=.2,shape=0):
    q=np.array([.01,.1,1.,2.,4.])
    cold=np.array([3.,2.,1.,.1,.01])*scale
    hot=np.array([.001,.01,.1,1.,2.])*scale
    if shape==1:hot=cold.copy()
    if shape==2:hot*=0.
    A=[(q,cold+hot),(q,cold),(q,hot)]
    rho,_,_=moments(A,m0)
    w=float(rho[2]/(rho[1]+rho[2]))
    row=dict(z=z,hot_energy_fraction=w,cold_part_split_k10=cold_delta,hot_part_split_k10=hot_delta,
             energy_weighted_split_k10=float(np.array([cold_delta,hot_delta])@np.array([1-w,w])))
    return A,[row],MP/(m0*(1+z))


def valid_cases():
    for z in (0,5,20):
        for scale in (1e-90,1.,1e90):
            for dc,dh in ((.8,.2),(.2,.8)):
                yield f'z{z}_s{scale}_d{dc}',fixture(z=z,scale=scale,cold_delta=dc,hot_delta=dh)


def adverse_cases():
    yield 'equal_contrasts',fixture(cold_delta=.8,hot_delta=.8)
    yield 'equal_shape',fixture(shape=1)
    yield 'negative_splitp',fixture(cold_delta=-.8,hot_delta=-.2)
    yield 'zero_component',fixture(shape=2)
    yield 'relativistic_m0_1',fixture(m0=1.)
    yield 'intermediate_m0_10',fixture(m0=10.)
    A,rows,T0=fixture()
    for name,patch in [('bad_weight',{'hot_energy_fraction':.3}),('zero_weight',{'hot_energy_fraction':0.}),
                       ('one_weight',{'hot_energy_fraction':1.}),('wrong_mixed',{'energy_weighted_split_k10':.7}),
                       ('nonfinite_delta',{'cold_part_split_k10':np.nan}),('nonfinite_mixed',{'energy_weighted_split_k10':np.inf}),
                       ('tiny_covariance',{'hot_part_split_k10':np.nextafter(.8,0.),'energy_weighted_split_k10':.8})]:
        yield name,(A,[dict(rows[0],**patch)],T0)
    for name,T in [('negative_T0',-T0),('zero_T0',0.),('nan_T0',np.nan),('infinite_T0',np.inf)]:
        yield name,(A,rows,T)
    for name,F in [('all_negative',-1.),('zero_joined',0.),('normalization_overflow',1e308)]:
        B=[(q,f.copy()) for q,f in A]
        with np.errstate(over='ignore'):B[0]=(B[0][0],B[0][1]*F)
        yield name,(B,rows,T0)


class PressureAdmission(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pressure=staticmethod(load_pressure(Path(__file__).with_name('finite_cooling_pair_split_tracer_reference.py')))

    def test_adverse(self):
        for name,args in adverse_cases():
            with self.subTest(name=name),self.assertRaises(ValueError):self.pressure(*args)

    def test_valid_unchanged(self):
        for name,(A,rows,T0) in valid_cases():
            with self.subTest(name=name):
                r=rows[0];m0=1./(1+r['z'])*MP/T0;rho,P,S=moments(A,m0)
                adj=(5*P-S)/(3*(rho+P));w=r['hot_energy_fraction']
                delta=np.array([r['cold_part_split_k10'],r['hot_part_split_k10']])
                splitp=np.average(adj[1:]*delta,weights=[1-w,w]);mixed=adj[0]*r['energy_weighted_split_k10']
                cov=w*(1-w)*(adj[2]-adj[1])*(delta[0]-delta[1])
                expected=[dict(z=r['z'],k_h_per_Mpc=10.,cold_hot_adiabatic_speed_squared=adj[1:].tolist(),
                               assigned_single_to_separate_pressure_at_fixed_split_contrasts=float(mixed/splitp),
                               additive_covariance_term_per_total_density_and_cdm_delta=float(cov))]
                result=self.pressure(A,rows,T0)
                self.assertEqual(result,expected);json.dumps(result,allow_nan=False)
                self.assertLess(abs((mixed-splitp)/cov-1.),2e-6)
                self.assertLess(abs(np.average(adj[1:],weights=(rho+P)[1:])/adj[0]-1.),3e-7)

    def test_none(self):
        self.assertIsNone(self.pressure([],[],None))


if __name__=='__main__':unittest.main()
