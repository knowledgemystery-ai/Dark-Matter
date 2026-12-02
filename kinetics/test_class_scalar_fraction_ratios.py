"""AST-isolated analyze() admission regression; synthetic inputs, not CLASS runs."""
import ast
import json
from pathlib import Path
import tempfile
import unittest
import warnings
import numpy as np
from scipy.optimize import brentq

SOURCE=Path(__file__).with_name('class_archived_scalar_fraction_counterfactual_reference.py')
FRACTIONS={'000':0.,'0002':.002,'001':.01,'010':.10,'050':.50,'all':1.}
OMEGA_B=.02237

def case_name(a,raw=False):
    return f'scalar_fraction_{a}'+('_raw' if raw else '_smooth')

def execute(source,mode='valid',retained=.12):
    node=next(n for n in ast.parse(source.read_text()).body if isinstance(n,ast.FunctionDef) and n.name=='analyze')
    def read(out,case,i): return case
    def at(case,k):
        k=np.asarray(k); base=case==case_name('000')
        if mode=='ratio_overflow': return np.full_like(k,1e-300 if base else 1e300)
        if mode=='ratio_underflow': return np.full_like(k,1e300 if base else 1e-300)
        if mode=='zero_power': return np.full_like(k,0. if base else 1.)
        if mode=='negative_power': return np.full_like(k,-1.)
        if mode=='nonfinite_power': return np.full_like(k,np.inf if base else 1.)
        if mode=='root_invalid' and k.size==1: return np.full_like(k,1. if base else np.inf)
        return np.ones_like(k) if base else 1/(1+k)
    def transfer(out,case,i,z,k):
        b=np.full_like(k,-1.);c=np.full_like(k,-2.);s=np.full_like(k,-.5)
        base=case==case_name('000')
        if base:
            if mode=='baseline_zero': b[:]=c[:]=0.
            if mode=='baseline_positive': b[:]=c[:]=1.
            if mode=='baseline_overflow': c[:]=-1e308
            if mode=='growth_overflow': b[:]=0.;c[:]=-1e-300
            if mode=='cold_overflow': c[:]=-1e-308
            if mode=='signed_overflow': b[:]=0.;c[:]=-1e-160
            return b,c,None
        if mode=='cold_zero': b[0]=c[0]=0. # deliberately off probe
        if mode=='cold_overflow': c[:]=-1e308
        if mode=='missing_scalar': s=None
        if mode=='weight_overflow': b[:]=0.;c[:]=-1e-300;s[:]=1e300
        if mode=='signed_overflow': b[:]=0.;c[:]=-1.;s[:]=1e160
        if mode=='residual_overflow': s[:]=1e200
        if mode=='growth_overflow': c[:]=-1e300
        return b,c,s
    ns=dict(np=np,json=json,brentq=brentq,FRACTIONS=FRACTIONS,OMEGA_B=OMEGA_B,case_name=case_name,at=at,read=read,transfer=transfer)
    exec(compile(ast.Module(body=[node],type_ignores=[]),str(source),'exec'),ns)
    with tempfile.TemporaryDirectory() as d, warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        p=Path(d);(p/'manifest.json').write_text(json.dumps({'components':[{'omega_h2_from_retained_rest_count':retained}]}))
        return ns['analyze'](p,['010'] if mode=='ratio_underflow' else ['0002','001','010','050','all'],[] if mode=='ratio_underflow' else ['001'],p)

CASES=[('baseline_zero',.12),('baseline_positive',.12),('baseline_overflow',1e308),('cold_zero',.12),('cold_overflow',1e308),('missing_scalar',.12),('ratio_overflow',.12),('ratio_underflow',.12),('zero_power',.12),('negative_power',.12),('nonfinite_power',.12),('root_invalid',.12),('weight_overflow',.12),('signed_overflow',.12),('residual_overflow',.12),('growth_overflow',.12),('valid',0.),('valid',-1.),('valid',True),('valid',float('inf')),('valid',float('nan')),('valid',1e-300),('valid',10**400)]

class FractionRatios(unittest.TestCase):
    def test_invalid(self):
        for mode,retained in CASES:
            with self.subTest(mode=mode,retained=retained),self.assertRaises(ValueError):
                execute(SOURCE,mode,retained)
    def test_valid(self):
        result=execute(SOURCE)
        self.assertEqual(len(result['rows']),3)
        json.dumps(result,allow_nan=False)
        for row in result['rows']:
            for case in row['cases'].values():
                self.assertAlmostEqual(case['first_bracketed_power_half_h_per_Mpc'],1.)
                self.assertEqual(case['probes_below_0p05_count'],0)
                np.testing.assert_allclose(case['total_linear_power_ratio'],1/(1+np.array(row['k_h_per_Mpc'])),rtol=0,atol=0)

if __name__=='__main__': unittest.main()
