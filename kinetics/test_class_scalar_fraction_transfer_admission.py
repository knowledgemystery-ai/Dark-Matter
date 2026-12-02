"""Isolated regression for CLASS scalar-fraction transfer admission.

Only the exact transfer function is loaded; no CLASS solver is invoked.
Run with python (and python -O) -m unittest test_class_scalar_fraction_transfer_admission.
"""
import ast
from decimal import Decimal
from pathlib import Path
import re
import tempfile
import unittest
import numpy as np
from scipy.interpolate import PchipInterpolator


source=Path(__file__).with_name('class_archived_scalar_fraction_counterfactual_reference.py')
node=next(n for n in ast.parse(source.read_text()).body
          if isinstance(n,ast.FunctionDef) and n.name=='transfer')
ns=dict(np=np,re=re,Decimal=Decimal,PchipInterpolator=PchipInterpolator)
exec(compile(ast.Module(body=[node],type_ignores=[]),str(source),'exec'),ns)
transfer=ns['transfer']


class TransferAdmission(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.out=Path(self.temp.name)
        self.file=self.out/'fixture_00_z1_tk.dat'
        self.table=np.array([[.1,-1.,-2.,-.1],[1.,-2.,-3.,-.2],[10.,-3.,-4.,-.3]])
        self.query=np.array([.1,.3,1.,3.,10.])

    def sample(self,token,z=5,k=None,table=None,scalar=True):
        if table is None: table=self.table
        if k is None: k=self.query
        header='# Transfer functions T_i(k) at redshift z='+token if token is not None else '# no marker'
        labels='# 1:k (h/Mpc) 2:d_b 3:d_cdm'+(' 4:d_ncdm[0]' if scalar else '')
        with self.file.open('w') as f:
            f.write(header+'\n'+labels+'\n')
            np.savetxt(f,table if scalar else table[:,:3],fmt='%.17g')
        return transfer(self.out,'fixture',1,z,k)

    def test_redshift(self):
        for z in (0,5,20):
            for token in (str(z)+'.5',str(z)+'.00000000000000000001',str(z)+'.bad'):
                with self.subTest(z=z,token=token),self.assertRaises(ValueError):
                    self.sample(token,z)
        for token in ('4','5e1','nan','inf','5 redshift z=20','5_0','5.0junk',None):
            with self.subTest(token=token),self.assertRaises(ValueError):
                self.sample(token)

    def test_queries(self):
        for k in ([.05,1.],[1.,20.],[0.,1.],[-1.,1.],[np.nan,1.],[1.,np.inf],[],[[.1,1.]]):
            with self.subTest(k=k),self.assertRaises(ValueError):
                self.sample('5',k=k)

    def test_tables(self):
        bad=self.table.copy();bad[1,1]=np.inf
        for t in (bad,self.table[[0,0,2]],self.table[::-1],self.table*np.array([-1,1,1,1]),self.table[:1]):
            with self.subTest(t=t),self.assertRaises(ValueError):
                self.sample('5',table=t)

    def test_valid_queries(self):
        rng=np.random.default_rng(20261202)
        for z in (0,5,20):
            for scalar in (False,True):
                for rep in range(12):
                    k=np.r_[.1,10.,np.exp(rng.uniform(np.log(.1),np.log(10.),12))]
                    t=self.table.copy();t[:,1:]=rng.normal(size=(3,3))
                    expected=PchipInterpolator(np.log(t[:,0]),t[:,1:],axis=0)(np.log(k))
                    with self.subTest(z=z,scalar=scalar,rep=rep):
                        actual=self.sample(str(z),z,k,t,scalar)
                        for i in range(2+int(scalar)):
                            np.testing.assert_array_equal(actual[i],expected[:,i])
                        if not scalar: self.assertIsNone(actual[2])

    def test_equivalent_redshifts(self):
        for z,token in ((0,'0.0'),(0,'-0'),(5,'5.'),(5,'5.000000'),(5,'5e0'),(20,'2e1'),(20,'+20')):
            with self.subTest(z=z,token=token):
                for a,b in zip(self.sample(token,z),self.sample(str(z),z)):
                    np.testing.assert_array_equal(a,b)


if __name__=='__main__':
    unittest.main()
