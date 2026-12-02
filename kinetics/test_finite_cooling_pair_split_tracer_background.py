"""Synthetic end-to-end audit admission, not a native CLASS solver replay."""
import ast
import json
from pathlib import Path
import re
import tempfile
import unittest

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator


def load(path):
    names={'indices','split_background','transfer','audit'}
    nodes=[n for n in ast.parse(path.read_text()).body if isinstance(n,ast.FunctionDef) and n.name in names]
    ns=dict(np=np,re=re,CubicSpline=CubicSpline,PchipInterpolator=PchipInterpolator,
            ONE='finite_cooling_pairmix_tracer_ratio5_s14_sync',
            TWO='finite_cooling_pairmix_tracer_ratio5_s14_split_sync',
            PROMPT='finite_cooling_tracer_ratio5_s14_sync')
    exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),ns)
    return ns


class Fixture:
    def __init__(self,root):
        self.paths=[root/t for t in ('joined','split','prompt')]
        for p in self.paths:p.mkdir()
        tags=['finite_cooling_pairmix_tracer_ratio5_s14_sync','finite_cooling_pairmix_tracer_ratio5_s14_split_sync','finite_cooling_tracer_ratio5_s14_sync']
        self.psd=[root/'joined.dat',root/'prompt.dat',self.paths[1]/'finite_pair_only_ratio5_s14.dat']
        q=np.array([.01,.1,1.,2.]);f=np.array([4.,2.,1.,.5])
        for p,m in zip(self.psd,(4.,3.,1.)):np.savetxt(p,np.c_[q,m*f])
        self.path=self.paths[1]/(tags[1]+'_00_background.dat')
        self.labels=['z','proper time [Gyr]','(.)rho_ncdm[0]','(.)rho_ncdm[1]','(.)p_ncdm[0]']
        self.data=np.array([[30,1,3,2,.2],[20,2,3,1.5,.2],[5,3,3,1,.1],[0,4,3,.5,.1]],float)
        grid=np.array([.015,.1,1.,10.]);den=np.array([-2.,-3.,-4.,-5.])
        cold=np.array([.9,.8,.7,.6]);hot=np.array([.5,.4,.3,.2]);mix=.75*cold+.25*hot
        for i,z in enumerate((0,5,20),1):
            for j,(p,t) in enumerate(zip(self.paths,tags)):
                x=np.c_[grid,den,den*cold,den*hot] if j==1 else np.c_[grid,den,den*(mix if j==0 else cold)]
                h=f'# Transfer functions T_i(k) at redshift z={z}\n# 1:k (h/Mpc) 2:d_cdm 3:d_ncdm[0]'+(' 4:d_ncdm[1]' if j==1 else '')
                with (p/f'{t}_00_z{i}_tk.dat').open('w') as f:
                    f.write(h+'\n');np.savetxt(f,x,fmt='%.17g')

    @staticmethod
    def header(labels):return '# '+'  '.join(f'{i+1}:{v}' for i,v in enumerate(labels))

    def write(self,h,a):
        with self.path.open('w') as f:
            f.write('# CLASS background quantities\n'+h+'\n');np.savetxt(f,a,fmt='%.17g')

    def audit(self,ns):return ns['audit'](*self.paths,*self.psd[:2])

    def adverse(self):
        h=self.header(self.labels);a=self.data
        cases=[('duplicate_index',h.replace('4:(.)rho','3:(.)rho'),a),
               ('duplicate_label',h+' 6:(.)rho_ncdm[1]',np.c_[a,a[:,2]]),
               ('zero_index',h.replace('3:(.)rho','0:(.)rho'),a),
               ('leading_zero_index',h.replace('3:(.)rho','03:(.)rho'),a),
               ('ambiguous_header',h+'\n'+h,a),
               ('wrong_species',h.replace('rho_ncdm[1]','rho_ncdm[2]'),a),
               ('extra_species',h+' 6:(.)rho_ncdm[2]',np.c_[a,a[:,3]]),
               ('unlabelled_column',h,np.c_[a,a[:,3]]),
               ('unbacked_label',h+' 6:extra',a),
               ('label_alias',h.replace('3:(.)rho_ncdm[0]','3:(.)rho_ncdm[0] wrong'),a),
               ('truncated_high_z',h,a[2:]),('truncated_low_z',h,a[:-1]),
               ('ascending_z',h,a[::-1]),('unsorted_z',h,a[[0,2,1,3]]),
               ('duplicate_z',h,a[[0,1,1,3]]),('single_row',h,a[:1])]
        for name,col,val in [('nan_z',0,np.nan),('inf_z',0,np.inf),('minus_one_z',0,-1.),
                             ('negative_density',2,-1.),('zero_density',2,0.),('negative_hot',3,-1.),
                             ('zero_hot',3,0.),('nan_density',2,np.nan),('inf_density',3,np.inf)]:
            b=a.copy();b[-1 if col==0 else 1,col]=val;cases.append((name,h,b))
        for name,cold,hot in [('zero_total',-1.,1.),('overflow_total',1e308,1e308),
                              ('underflow_fraction',1e308,np.nextafter(0.,1.)),('rounded_one_fraction',1e-200,1e200)]:
            b=a.copy();b[1,2:4]=[cold,hot];cases.append((name,h,b))
        return cases

    def valid(self):
        a=self.data;h=self.header(self.labels);yield 'canonical',h,a
        rng=np.random.default_rng(20261202)
        for i in range(24):
            o=rng.permutation(len(self.labels));yield f'permutation_{i}',self.header([self.labels[j] for j in o]),a[:,o]
        b=a.copy();b[-1,0]=-.5;yield 'future_bracket',h,b
        b=a.copy();b[:,0]=[40.,25.,6.,0.];yield 'interpolated_redshift',h,b


class BackgroundAdmission(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.ns=load(Path(__file__).with_name('finite_cooling_pair_split_tracer_reference.py'))
    def setUp(self):
        d=tempfile.TemporaryDirectory();self.addCleanup(d.cleanup);self.f=Fixture(Path(d.name))
    def test_rejects_adverse_background(self):
        for name,h,a in self.f.adverse():
            with self.subTest(name=name):
                self.f.write(h,a)
                with self.assertRaises(ValueError):self.f.audit(self.ns)
    def test_valid_column_permutations_and_interpolation(self):
        self.f.write(self.f.header(self.f.labels),self.f.data);baseline=self.f.audit(self.ns)
        self.assertEqual([r['hot_energy_fraction'] for r in baseline['rows']],[1/7,1/4,1/3])
        for name,h,a in self.f.valid():
            with self.subTest(name=name):
                self.f.write(h,a);receipt=self.f.audit(self.ns)
                if name.startswith('permutation') or name=='canonical':self.assertEqual(receipt,baseline)
                else:
                    frac=a[:,3]/(a[:,2]+a[:,3]);expected=np.interp(np.log1p([0,5,20]),np.log1p(a[::-1,0]),frac[::-1])
                    np.testing.assert_array_equal([r['hot_energy_fraction'] for r in receipt['rows']],expected)
                json.dumps(receipt,allow_nan=False)


if __name__=='__main__':unittest.main()
