"""AST-isolated analyze() admission regression; synthetic inputs, not CLASS runs."""
import ast
import copy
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

def execute(source,mode='valid',retained=.12,*,manifest_text=None,legacy=True):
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
        p=Path(d)
        (p/'manifest.json').write_text(json.dumps({'components':[{'omega_h2_from_retained_rest_count':retained}]}) if manifest_text is None else manifest_text)
        return ns['analyze'](p,['010'] if mode=='ratio_underflow' else ['0002','001','010','050','all'],[] if mode=='ratio_underflow' else ['001'],p,allow_legacy_density_only=legacy)

CASES=[('baseline_zero',.12),('baseline_positive',.12),('baseline_overflow',1e308),('cold_zero',.12),('cold_overflow',1e308),('missing_scalar',.12),('ratio_overflow',.12),('ratio_underflow',.12),('zero_power',.12),('negative_power',.12),('nonfinite_power',.12),('root_invalid',.12),('weight_overflow',.12),('signed_overflow',.12),('residual_overflow',.12),('growth_overflow',.12),('valid',0.),('valid',-1.),('valid',True),('valid',float('inf')),('valid',float('nan')),('valid',1e-300),('valid',10**400)]

DENSITY='omega_h2_from_retained_rest_count'
COUNT='rest_number_per_today_Tgamma_cube'

def producer_manifest():
    return {'snapshot_a':1e-10,'components':[
        {'file':'stable.dat','mass_eV':20e6,COUNT:.12/(.16*20e6),DENSITY:.12},
        {'file':'scalar.dat','mass_eV':86.,COUNT:3.036e-10/(.16*86.),DENSITY:3.036e-10}]}

def adverse_manifests():
    m=producer_manifest()
    def edit(i,key,value):
        n=copy.deepcopy(m);n['components'][i][key]=value;return json.dumps(n)
    def drop(i,key):
        n=copy.deepcopy(m);del n['components'][i][key];return json.dumps(n)
    cases={'reversed':json.dumps({'components':m['components'][::-1]}),
           'partial_native':json.dumps({'components':m['components'][:1]}),
           'legacy_extra_top_key':json.dumps({'components':[{DENSITY:.12}],'snapshot_a':1e-10}),
           'legacy_extra_row_key':json.dumps({'components':[{DENSITY:.12,'file':'stable.dat'}]}),
           'duplicate_density':json.dumps(m).replace('"'+DENSITY+'": 0.12','"'+DENSITY+'": 0.12, "'+DENSITY+'": 0.06',1),
           'duplicate_components':json.dumps(m).replace('"components":','"components": [], "components":',1),
           'duplicate_metadata':json.dumps(m).replace('"snapshot_a":','"snapshot_a": 0, "snapshot_a":',1),
           'nonobject':'[]','wrong_components_type':'{"components": {}}',
           'empty_components':'{"components": []}',
           'third_component':json.dumps({'components':m['components']+[m['components'][0]]}),
           'missing_count':drop(0,COUNT),'missing_scalar_density':drop(1,DENSITY),
           'wrong_stable_name':edit(0,'file','scalar.dat'), 'wrong_scalar_name':edit(1,'file','other.dat'),
           'wrong_stable_mass':edit(0,'mass_eV',1e6),'wrong_scalar_mass':edit(1,'mass_eV',87.),
           'doubled_stable_count':edit(0,COUNT,2*m['components'][0][COUNT]),
           'doubled_scalar_density':edit(1,DENSITY,2*m['components'][1][DENSITY]),
           'bool_count':edit(0,COUNT,True),'string_density':edit(1,DENSITY,'3.036e-10'),
           'zero_count':edit(0,COUNT,0.),'negative_count':edit(1,COUNT,-1.),
           'infinite_density':edit(1,DENSITY,float('inf')),'nan_count':edit(1,COUNT,float('nan')),
           'huge_integer':edit(0,COUNT,10**400),'factor_overflow':edit(0,COUNT,5e-324),
           'factor_underflow':edit(1,DENSITY,5e-324)}
    return cases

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
    def test_manifest_admission(self):
        for label,manifest in adverse_manifests().items():
            for legacy in (False,True):
                with self.subTest(label=label,legacy=legacy),self.assertRaises(ValueError):
                    execute(SOURCE,manifest_text=manifest,legacy=legacy)
    def test_native_and_legacy_scope(self):
        manifest=json.dumps(producer_manifest())
        a=execute(SOURCE,manifest_text=manifest,legacy=False)
        self.assertEqual(a,execute(SOURCE,manifest_text=manifest,legacy=True))
        with self.assertRaises(ValueError): execute(SOURCE,legacy=False)
        b=execute(SOURCE,legacy=True)
        self.assertNotIn('Legacy density-only',a['scope'])
        self.assertIn('producer metadata unverified',b['scope'])
        self.assertEqual({k:v for k,v in a.items() if k!='scope'}, {k:v for k,v in b.items() if k!='scope'})

if __name__=='__main__': unittest.main()
