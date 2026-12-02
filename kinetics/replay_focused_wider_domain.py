"""Compare pinned wider_default functions using synthetic native-format tables.
Usage: python [-O] -W error replay.py old.py new.py helpers.py
The first two paths contain the extracted functions; helpers.py contains the
exact fields and transfer functions of the pinned reader. No native solver.
"""
import json
import re
import sys
import tempfile
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
PREFIX="finite_cooling_pairmix_tracer_ratio5_s14"
ONE=PREFIX+"_sync"
B=PREFIX+"_wide_higher_sync"

def load(path):
    env=dict(globals())
    exec(compile(Path(sys.argv[3]).read_text(),sys.argv[3],"exec"),env)
    exec(compile(Path(path).read_text(),path,"exec"),env)
    return env["wider_default"]

old,new=map(load,sys.argv[1:3])
BASE_K=[.01,.015,.1,1.,4.,8.,10.,16.,20.,22.,24.]
BASE_INI={"root":"old","P_k_max_h/Mpc":"10","l_max_ncdm":"36","ncdm_fluid_trigger_tau_over_tau_k":"30","N_ncdm":"1"}
WIDE_INI={**BASE_INI,"root":"wide","P_k_max_h/Mpc":"24","l_max_ncdm":"50","ncdm_fluid_trigger_tau_over_tau_k":"60"}

def write_table(path,k,values,z,species=1):
    header=('# redshift z='+str(z)+'\n' if z is not None else '# no redshift\n')
    header+='# 1:k (h/Mpc) 2:d_cdm 3:d_ncdm[0]'+(' 4:d_ncdm[1]' if species==2 else '')+'\n'
    path.write_text(header+''.join(f'{x:.17g} -1 {-v:.17g}'+(' -0.9' if species==2 else '')+'\n' for x,v in zip(k,values)))

def call(fn,p):
    try:
        x=fn(p)
        return {'kind':'finite','receipt':json.loads(json.dumps(x,allow_nan=False))}
    except Exception as e:
        return {'kind':type(e).__name__,'message':str(e).replace(str(p),'<fixture>')}

def run(case):
    name=case['name']; kind=case['kind']; target=case.get('target','wide'); iz=case.get('iz',3)
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)
        a,b=BASE_INI.copy(),WIDE_INI.copy()
        if kind=='extra_ini': b['unexpected']='1'
        if kind=='missing_ini': del b['N_ncdm']
        if kind=='unchanged_setting': b['l_max_ncdm']=a['l_max_ncdm']
        if kind=='other_change': b['N_ncdm']='2'
        for n,d in [(ONE,a),(B,b)]: (p/(n+'.ini')).write_text(''.join(f'{k} = {v}\n' for k,v in d.items()))
        for i,z in enumerate((0,5,20),1):
            for n,t in [(ONE,'base'),(B,'wide')]:
                k=BASE_K.copy(); z0=z; species=1
                active=i==iz and (target==t or target=='both')
                if active and kind=='lower_gap': k=[x for x in k if x>.015]
                if active and kind=='upper_base_gap': k=[x for x in k if x<10.]
                if active and kind=='upper_wide_gap': k=[x for x in k if x<22.]
                if active and kind=='wrong_z': z0=z+1
                if active and kind=='missing_z': z0=None
                if active and kind=='multi_species': species=2
                if active and kind=='exact_bounds': k=[x for x in k if .015<=x<=(10. if t=='base' else 22.)]
                vals=[.9-.015*x if t=='base' else .9-.024*x for x in k]
                if active and kind=='no_crossing': vals=[.8]*len(k)
                if active and kind=='first_below': vals=[.4]+[.8]*(len(k)-1)
                if active and kind=='equal_predecessor': vals=[.8 if x<8 else .5 if x==8 else .4 for x in k]
                if active and kind=='overflow': vals=[-1e308 if t=='base' else 1e308]*len(k)
                if active and kind=='small_signed': vals=[.9-.0001*x for x in k]
                write_table(p/f'{n}_00_z{i}_tk.dat',k,vals,z0,species)
        o,n=call(old,p),call(new,p)
    return {'name':name,'adverse':case.get('adverse',True),'old':o,'new':n,'exact':o==n}

cases=[]
for iz in (1,2,3):
    for target in ('base','wide'):
        for kind in ('lower_gap','wrong_z','missing_z','multi_species'):
            cases.append(dict(name=f'{kind}-{target}-z{iz}',kind=kind,target=target,iz=iz))
    for kind,target in [('upper_base_gap','base'),('upper_wide_gap','wide'),('first_below','wide'),('equal_predecessor','wide'),('overflow','both')]:
        cases.append(dict(name=f'{kind}-z{iz}',kind=kind,target=target,iz=iz))
for kind in ('extra_ini','missing_ini','unchanged_setting','other_change'):
    cases.append(dict(name=kind,kind=kind))
for iz in (1,2,3):
    for kind,target in [('exact_bounds','both'),('no_crossing','wide'),('small_signed','both')]:
        cases.append(dict(name=f'{kind}-z{iz}',kind=kind,target=target,iz=iz,adverse=False))
cases.append(dict(name='normal',kind='normal',adverse=False))
rows=[run(c) for c in cases]
adverse=[r for r in rows if r['adverse']]; valid=[r for r in rows if not r['adverse']]
summary=dict(adverse=len(adverse),old_finite=sum(r['old']['kind']=='finite' for r in adverse),new_valueerror=sum(r['new']['kind']=='ValueError' for r in adverse),valid=len(valid),valid_exact=sum(r['exact'] and r['old']['kind']=='finite' for r in valid))
print(json.dumps(dict(optimized=not __debug__,summary=summary,cases=rows),indent=2,allow_nan=False))
if summary['new_valueerror']!=len(adverse) or summary['valid_exact']!=len(valid):
    sys.exit(1)
