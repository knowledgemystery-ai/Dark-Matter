"""Regression on actual AST-isolated split tracer readers; no native solver."""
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
            PREFIX='finite_cooling_pairmix_tracer_ratio5_s14',
            ONE='finite_cooling_pairmix_tracer_ratio5_s14_sync',
            TWO='finite_cooling_pairmix_tracer_ratio5_s14_split_sync',
            PROMPT='finite_cooling_tracer_ratio5_s14_sync')
    exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),ns)
    return ns


def table(p,z,labels,data):
    with p.open('w') as f:
        f.write(f'# Transfer functions T_i(k) at redshift z={z}\n{labels}\n')
        np.savetxt(f,data,fmt='%.17g')


class Fixture:
    def __init__(self,root):
        self.root=root
        self.paths=[root/t for t in ('joined','split','prompt')]
        for p in self.paths:p.mkdir()
        self.tags=['finite_cooling_pairmix_tracer_ratio5_s14_sync','finite_cooling_pairmix_tracer_ratio5_s14_split_sync','finite_cooling_tracer_ratio5_s14_sync']
        self.psd=[root/'joined.dat',root/'prompt.dat',self.paths[1]/'finite_pair_only_ratio5_s14.dat']
        q=np.array([.01,.1,1.,2.]);f=np.array([4.,2.,1.,.5])
        for p,m in zip(self.psd,(4.,3.,1.)):np.savetxt(p,np.c_[q,m*f])
        p=self.paths[1]/(self.tags[1]+'_00_background.dat')
        with p.open('w') as f:
            f.write('# 1:z 2:(.)rho_ncdm[0] 3:(.)rho_ncdm[1]\n')
            np.savetxt(f,np.array([[30,3,1],[20,3,1],[5,3,1],[0,3,1]]))
        self.grid=np.array([.015,.1,1.,10.]);self.den=np.array([-2.,-3.,-4.,-5.])
        self.cold=np.array([.9,.8,.7,.6]);self.hot=np.array([.5,.4,.3,.2]);self.mix=.75*self.cold+.25*self.hot
        self.single='# 1:k (h/Mpc) 2:d_cdm 3:d_ncdm[0]'
        self.double=self.single+' 4:d_ncdm[1]'
        self.data=np.c_[self.grid,self.den,self.den*self.cold,self.den*self.hot]
        self.path=self.paths[1]/(self.tags[1]+'_00_z3_tk.dat')
        self.reset()

    def reset(self):
        for i,z in enumerate((0,5,20),1):
            for j,(p,t) in enumerate(zip(self.paths,self.tags)):
                x=self.data if j==1 else np.c_[self.grid,self.den,self.den*(self.mix if j==0 else self.cold)]
                table(p/f'{t}_00_z{i}_tk.dat',z,self.double if j==1 else self.single,x)

    def audit(self,ns):return ns['audit'](*self.paths,*self.psd[:2])

    def adverse(self):
        h=self.double;a=self.data
        cases=[('duplicate_index',20,h.replace('4:d_ncdm[1]','3:d_ncdm[1]'),a),
               ('duplicate_name',20,h.replace('4:d_ncdm[1]','4:d_ncdm[0]'),a),
               ('zero_index',20,h.replace('2:d_cdm','0:d_cdm'),a),
               ('wrong_units',20,h.replace('h/Mpc','1/Mpc'),a),
               ('wrong_first_label',20,h.replace('1:k','1:tau'),a),
               ('ambiguous_header',20,h+'\n'+h,a),
               ('wrong_species',20,h.replace('d_ncdm[1]','d_ncdm[2]'),a),
               ('extra_species',20,h+' 5:d_ncdm[2]',np.c_[a,a[:,3]]),
               ('extra_unlabelled_column',20,h,np.c_[a,a[:,3]]),
               ('wrong_redshift',5,h,a),('rounded_redshift','20.0000000000000000001',h,a),
               ('truncated_high_k',20,h,a[:-1]),('truncated_low_k',20,h,a[1:]),
               ('descending_k',20,h,a[::-1]),('duplicate_k',20,h,a[[0,1,1,3]]),('single_row',20,h,a[:1])]
        for label,col,val in [('positive_cdm',1,1.),('zero_cdm',1,0.),('tiny_cdm',1,-np.nextafter(0.,1.)),('nan_cdm',1,np.nan),('inf_cdm',1,-np.inf),('inf_species',3,np.inf),('nan_species',2,np.nan),('zero_k',0,0.)]:
            b=a.copy();b[1,col]=val;cases.append((label,20,h,b))
        return cases


class TransferAdmission(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ns=load(Path(__file__).with_name('finite_cooling_pair_split_tracer_reference.py'))

    def setUp(self):
        d=tempfile.TemporaryDirectory();self.addCleanup(d.cleanup);self.f=Fixture(Path(d.name))

    def test_audit_refuses_adverse(self):
        for name,z,h,a in self.f.adverse():
            with self.subTest(name=name):
                table(self.f.path,z,h,a)
                with self.assertRaises(ValueError):self.f.audit(self.ns)

    def test_species_order_and_focused_api(self):
        baseline=self.f.audit(self.ns)
        a=self.f.data;h='# 1:k (h/Mpc) 2:d_cdm 3:d_ncdm[1] 4:d_ncdm[0]'
        table(self.f.path,20,h,a[:,[0,1,3,2]])
        self.assertEqual(self.f.audit(self.ns),baseline)
        k,v=self.ns['transfer'](self.f.path)
        np.testing.assert_array_equal(k,a[:,0]);np.testing.assert_array_equal(v,a[:,2:]/a[:,1,None])
        one=self.f.paths[0]/(self.f.tags[0]+'_00_z3_tk.dat')
        k,v=self.ns['transfer'](one);self.assertEqual(v.shape,(4,1))

    def test_valid_native_header_variants(self):
        baseline=self.f.audit(self.ns);rng=np.random.default_rng(20261202)
        for i in range(24):
            order=rng.permutation(3);labels=['d_cdm','d_ncdm[0]','d_ncdm[1]']
            h='#   1:k (h/Mpc)  '+'  '.join(f'{j+2}:{labels[k]}' for j,k in enumerate(order))+'  5:phi'
            a=np.c_[self.f.data[:,0],self.f.data[:,1:][:,order],rng.normal(size=4)]
            table(self.f.path,'2e1',h,a);self.assertEqual(self.f.audit(self.ns),baseline)


if __name__=='__main__':unittest.main()
