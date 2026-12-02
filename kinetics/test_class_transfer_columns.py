"""Scoped regression: malformed CLASS column provenance must not produce ratios.

Only AST-isolated reader functions are loaded; no CLASS solver is invoked.
"""
import ast
from decimal import Decimal
from pathlib import Path
import re
import tempfile
import unittest
import numpy as np
from scipy.interpolate import PchipInterpolator


def load(filename,name):
    path=Path(__file__).with_name(filename)
    node=next(n for n in ast.parse(path.read_text()).body
              if isinstance(n,ast.FunctionDef) and n.name==name)
    ns=dict(np=np,re=re,Decimal=Decimal,PchipInterpolator=PchipInterpolator)
    exec(compile(ast.Module(body=[node],type_ignores=[]),str(path),'exec'),ns)
    return ns[name]


transfer=load('class_archived_scalar_fraction_counterfactual_reference.py','transfer')
density_ratio=load('archived_class_scalar_tracer_reference.py','density_ratio')


class ColumnAdmission(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out=Path(temp.name)
        self.file=self.out/'fixture_00_z1_tk.dat'
        self.data=np.array([[.1,-1.,-2.,-.1],[1.,-2.,-3.,-.2],[10.,-3.,-4.,-.3]])
        self.grid=np.array([.1,.3,1.,3.,10.])
        self.header='# 1:k (h/Mpc) 2:d_b 3:d_cdm 4:d_ncdm[0]'

    def write(self,header,data):
        with self.file.open('w') as f:
            f.write('# Transfer functions T_i(k) at redshift z=5\n'+header+'\n')
            np.savetxt(f,data,fmt='%.17g')

    def test_column_provenance(self):
        h=self.header;a=self.data
        mutations=[(h.replace('4:d_ncdm[0]','3:d_ncdm[0]'),a),
                   (h+' 5:d_cdm',np.c_[a,[-7.,-8.,-9.]]),
                   *[(h.replace('3:d_cdm',i+':d_cdm'),a) for i in ('0','-3','+3','03','2.3','1','9')],
                   *[(h.replace(x,y),a) for x,y in [('1:k','1:tau'),('h/Mpc','1/Mpc'),(' (h/Mpc)',''),
                      ('2:d_b 3:d_cdm','3:d_cdm 2:d_b'),('d_cdm','d_cdm_extra'),('d_cdm','phi'),
                      ('1:k (h/Mpc) ',''),('3:d_cdm','3:d_cdm:extra')]],
                   (h,np.c_[a,[-7.,-8.,-9.]]),(h+' 5:phi',a),(h+'\n'+h,a)]
        for i,(header,data) in enumerate(mutations):
            self.write(header,data)
            for reader in (lambda:transfer(self.out,'fixture',1,5,self.grid),lambda:density_ratio(self.file,5)):
                with self.subTest(case=i,reader=reader),self.assertRaises(ValueError):
                    reader()

    def test_tracer_ratio_admission(self):
        def mutate(row,col,value):
            a=self.data.copy();a[row,col]=value;return a
        bad=[mutate(1,2,x) for x in (0.,1.,-np.inf,np.nan,-np.nextafter(0.,1.))]
        bad.extend([mutate(1,3,x) for x in (np.inf,np.nan)])
        bad.extend([self.data[[0,0,2]],self.data[::-1],mutate(0,0,0.),mutate(2,0,np.inf),self.data[:1]])
        for i,a in enumerate(bad):
            self.write(self.header,a)
            with self.subTest(case=i),self.assertRaises(ValueError):
                density_ratio(self.file,5)

    def test_valid_labels_and_optional_scalar(self):
        rng=np.random.default_rng(20261202)
        for scalar in (False,True):
            for rep in range(48):
                vals=rng.normal(size=(3,3));vals[:,1]=-np.exp(vals[:,1]);a=np.c_[self.data[:,0],vals]
                names=['d_b','d_cdm','d_ncdm[0]'] if scalar else ['d_b','d_cdm']
                a=a[:,:len(names)+1]
                order=rng.permutation(len(names));a=np.c_[a[:,0],a[:,1:][:,order],rng.normal(size=3)]
                labels=['k (h/Mpc)']+[names[i] for i in order]+['phi']
                self.write('#   '+'  '.join(f'{i+1}:{s}' for i,s in enumerate(labels)),a)
                actual=transfer(self.out,'fixture',1,5,self.grid)
                expected=PchipInterpolator(np.log(a[:,0]),a[:,1:],axis=0)(np.log(self.grid))
                for j,name in enumerate(names):
                    np.testing.assert_array_equal(actual[j],expected[:,labels.index(name)-1])
                if scalar:
                    k,r=density_ratio(self.file,5)
                    np.testing.assert_array_equal(k,a[:,0])
                    np.testing.assert_array_equal(r,a[:,labels.index('d_ncdm[0]')]/a[:,labels.index('d_cdm')])
                else:
                    self.assertIsNone(actual[2])


if __name__=='__main__':
    unittest.main()
