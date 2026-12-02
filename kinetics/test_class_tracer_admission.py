"""Scoped tracer header/domain regression; AST isolation, no CLASS execution."""
import ast
from decimal import Decimal
from pathlib import Path
import re
import tempfile
import unittest

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq


def load(path):
    nodes=[n for n in ast.parse(path.read_text()).body
           if isinstance(n,ast.FunctionDef) and n.name in {'density_ratio','extract'}]
    ns=dict(np=np,re=re,Decimal=Decimal,PchipInterpolator=PchipInterpolator,brentq=brentq)
    exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),ns)
    return ns['density_ratio'],ns['extract']


density_ratio,extract=load(Path(__file__).with_name('archived_class_scalar_tracer_reference.py'))


class TracerAdmission(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.out=Path(t.name)
        self.q=np.array([.01,.03,.1,.3,1.,3.,10.])
        self.r=np.array([1.,.98,.9,.66,.4,.22,.1])

    def write(self,z,i=1,q=None,r=None,case='fixture'):
        q=self.q if q is None else np.asarray(q)
        r=self.r if r is None else np.asarray(r)
        path=self.out/f'{case}_00_z{i}_tk.dat'
        with path.open('w') as f:
            f.write('# Transfer functions at redshift z='+z+'\n# 1:k (h/Mpc) 2:d_cdm 3:d_ncdm[0]\n')
            np.savetxt(f,np.c_[q,-np.ones_like(q),-r],fmt='%.17g')
        return path

    def test_invalid_redshifts(self):
        for token in ('6','50','5.1','5.000000000000000000000001','5.0junk',
                      '5..','5.0e1','5. redshift z=5','6 redshift z=5','nan','inf',''):
            with self.subTest(token=token),self.assertRaises(ValueError):
                density_ratio(self.write(token),5)

    def test_valid_redshift_tokens(self):
        for z in (0,5,20):
            for token in (str(z),f'{z}.0',f'{z}.',f'{z}e0',f'+{z:02d}'):
                with self.subTest(z=z,token=token):
                    q,r=density_ratio(self.write(token),z)
                    np.testing.assert_array_equal(q,self.q)
                    np.testing.assert_array_equal(r,self.r)

    def test_incomplete_probe_domains(self):
        for q in ([.02,.03,.1,.3,1.,3.,10.],[.01,.03,.1,.3,.5,.7,.99]):
            for bad_i in (1,2,3):
                for i,z in enumerate((0,5,20),1):
                    self.write(str(z),i,q=q if i==bad_i else self.q)
                with self.subTest(q=q,bad_i=bad_i),self.assertRaises(ValueError):
                    extract(self.out,['fixture'])

    def test_valid_probe_receipt(self):
        grid=np.array([.015,.03,.1,.3,.7,1.])
        for q in (self.q,np.array([.015,.03,.1,.3,.7,.9,1.])):
            for i,z in enumerate((0,5,20),1):
                for name,r in (('fixture',self.r),('second',self.r*.9)):
                    self.write(str(z),i,q,r,case=name)
            result=extract(self.out,['fixture','second'])
            for i,row in enumerate(result['rows']):
                self.assertEqual(row['z'],(0,5,20)[i])
                np.testing.assert_array_equal(row['k_h_per_Mpc'],grid)
                expected=[]
                for case,r in zip(row['cases'],(self.r,self.r*.9)):
                    f=PchipInterpolator(np.log(q),r)
                    v=f(np.log(grid));expected.append(v)
                    high=np.array([2.,4.,8.,10.]);high=high[high<=q[-1]]
                    j=np.flatnonzero((r[:-1]>.5)&(r[1:]<=.5))[0]
                    half=float(np.exp(brentq(lambda t:float(f(t))-.5,np.log(q[j]),np.log(q[j+1]))))
                    np.testing.assert_array_equal(case['ratio_at_probes'],v)
                    np.testing.assert_array_equal(case['optional_high_k_h_per_Mpc'],high)
                    np.testing.assert_array_equal(case['optional_high_k_ratio'],f(np.log(high)))
                    np.testing.assert_array_equal(case['native_k_h_per_Mpc'],q)
                    np.testing.assert_array_equal(case['native_delta_scalar_over_delta_cdm'],r)
                    self.assertEqual(case['first_sample_bracketed_amplitude_half_h_per_Mpc'],half)
                self.assertEqual(row['probe_max_variant_spread'],float(max(np.ptp(expected,axis=0))))
            self.assertEqual(result['anchor_diagnostics'],[])


if __name__=='__main__':
    unittest.main()
