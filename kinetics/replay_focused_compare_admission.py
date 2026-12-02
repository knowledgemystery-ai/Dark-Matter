"""Synthetic focused compare differential; not a native CLASS execution.

Run from a checkout of the correction: python -W error kinetics/replay_focused_compare_admission.py
Repeat with python -O -W error. For offline excerpts, pass --old, --new, --dependency.
"""
import argparse
import ast
import json
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.interpolate import PchipInterpolator

BASE='9e552afcdb3411e995df0866106ae803f773dc30'
FOCUS='kinetics/finite_cooling_focused_closure_reference.py'
DEPENDENCY='kinetics/finite_cooling_pair_split_tracer_reference.py'
PREFIX='finite_cooling_pairmix_tracer_ratio5_s14'
ONE=PREFIX+'_sync'
LABELS={
    'joined_on_l36':PREFIX+'_nfaon_l36_focus_sync',
    'joined_off_l36':PREFIX+'_nfaoff_focus_sync',
    'joined_off_l50':PREFIX+'_nfaoff_l50_focus_sync',
    'split_off_l36':PREFIX+'_split_nfaoff_focus_sync',
    'split_off_l36_rk':PREFIX+'_split_nfaoff_l36_rk_focus_sync',
    'duplicate_on_l36':PREFIX+'_duplicate_on_l36_focus_sync',
    'duplicate_on_l36_rk':PREFIX+'_duplicate_on_l36_rk_focus_sync',
    'joined_on_l36_rk':PREFIX+'_nfaon_l36_rk_focus_sync',
}

def extract(source,names):
    tree=ast.parse(source)
    found=[node for node in tree.body if isinstance(node,ast.FunctionDef) and node.name in names]
    if {node.name for node in found}!=set(names):raise RuntimeError('missing source functions')
    exec(compile(ast.Module(body=found,type_ignores=[]),'<source excerpts>','exec'),globals())

def tk(path,grid,ns=1,z='20'):
    grid=np.asarray(grid,dtype=float)
    values=np.column_stack([.9-.01*grid-.2*i for i in range(ns)])
    header='# Transfer functions at redshift z='+z+'\n# 1:k (h/Mpc) 2:d_cdm '+' '.join(f'{3+i}:d_ncdm[{i}]' for i in range(ns))+'\n'
    with path.open('w') as f:
        f.write(header);np.savetxt(f,np.column_stack((grid,-np.ones(len(grid)),-values)))

W=[1.,3.,5.,9.,12.]; G=[.5,2.,4.,6.,8.,10.]

def fixture(path):
    tk(path/f'{ONE}_00_z3_tk.dat',W)
    for key,name in LABELS.items():
        n=2 if key.startswith(('split','duplicate')) else 1
        tk(path/f'{name}_00_tk.dat',G,n)
        af=3 if '_off_' in key else 2
        (path/f'{name}.log').write_text('evolving mode k=1\n'*6+('switch on ncdm fluid\n' if af==2 else ''))
        d={'root':name,'ncdm_fluid_approximation':str(af),'l_max_ncdm':'50' if key.endswith('50') else '36','evolver':'0' if key.endswith('_rk') else '1','N_ncdm':str(n),'omega_ncdm':'0.001,0.001' if n==2 else '0.002'}
        for k,v in {'m_ncdm':'86','T_ncdm':'1','deg_ncdm':'1','use_ncdm_psd_files':'1','ncdm_psd_filenames':'f.dat','ncdm_quadrature_strategy':'2','ncdm_maximum_q':'20','ncdm_N_momentum_bins':'224'}.items():d[k]=','.join([v]*n)
        (path/f'{name}.ini').write_text(''.join(f'{k} = {v}\n' for k,v in d.items()))
        (path/f'{name}_00_background.dat').write_text('# 1:z 2:(.)rho_ncdm[0] 3:(.)rho_ncdm[1]\n40 3 1\n20 3 1\n0 3 1\n')

def outcome(fn,path,request):
    try:return {'kind':'returned','result':json.loads(json.dumps(fn(path,request),allow_nan=False))}
    except Exception as e:return {'kind':type(e).__name__,'message':str(e)}

def main():
    p=argparse.ArgumentParser()
    for k in ('old','new','dependency'):p.add_argument('--'+k,type=Path)
    a=p.parse_args()
    root=Path(__file__).resolve().parent.parent
    prev=a.old.read_text() if a.old else subprocess.check_output(['git','show',BASE+':'+FOCUS],cwd=root,text=True)
    curr=a.new.read_text() if a.new else (root/FOCUS).read_text()
    dep=a.dependency.read_text() if a.dependency else (root/DEPENDENCY).read_text()
    extract(dep,('fields','indices','split_background','transfer'))
    extract(prev,('match','compare'));old=compare
    extract(curr,('compare',));new=compare
    J='joined_on_l36';S='split_off_l36';D='duplicate_on_l36'
    scenarios=[('empty',[],None),('duplicates',[J,J],None),('unknown',['unknown'],None),('none',None,None),('string',J,None),('wide_two_species',[J],('wide',W,2,'20')),('wide_wrong_z',[J],('wide',W,1,'5')),('wide_low_outside',[J],('wide',[5.,7.,10.,12.],1,'20')),('wide_high_outside',[J],('wide',[1.,3.,5.,9.],1,'20')),('focus_wrong_z',[J],(J,G,1,'5')),('joined_two_species',[J],(J,G,2,'20')),('split_one_species',[S],(S,G,1,'20')),('duplicate_one_species',[D],(D,G,1,'20')),('split_three_species',[S],(S,G,3,'20')),('focus_missing_k4',[J],(J,[.5,2.,4.1,6.,8.,10.],1,'20')),('focus_missing_k10',[J],(J,[.5,2.,4.,6.,8.,10.1],1,'20')),('focus_ends_below_k10',[J],(J,[.5,2.,4.,6.,8.,9.],1,'20'))]
    results=[]
    for name,req,mutation in scenarios:
        with TemporaryDirectory() as tmp:
            d=Path(tmp);fixture(d)
            if mutation:
                key,grid,n,z=mutation
                target=d/(f'{ONE}_00_z3_tk.dat' if key=='wide' else f'{LABELS[key]}_00_tk.dat')
                tk(target,grid,n,z)
            a=outcome(old,d,req);b=outcome(new,d,req)
            if b['kind']!='ValueError':raise RuntimeError((name,b))
            results.append({'case':name,'old_kind':a['kind'],'new_kind':b['kind'],'old':a,'new':b})
    valid=[]
    requests=[[k] for k in LABELS]+[['joined_on_l36','joined_off_l36'],['joined_off_l36','joined_off_l50'],['joined_on_l36_rk','duplicate_on_l36_rk'],list(LABELS)]
    for req in requests:
        with TemporaryDirectory() as tmp:
            d=Path(tmp);fixture(d)
            a=outcome(old,d,req);b=outcome(new,d,req)
            if a['kind']!='returned' or b!=a:raise RuntimeError((req,a,b))
            valid.append({'cases':req,'exact':True,'result':a['result']})
    old_returns=sum(r['old_kind']=='returned' for r in results)
    if old_returns!=(9 if __debug__ else 12):raise RuntimeError('unexpected old baseline')
    print(json.dumps({'optimized':not __debug__,'numpy':np.__version__,'adverse':len(results),'old_returned':old_returns,'candidate_rejected':len(results),'valid_exact':len(valid),'negative':results,'positive':valid},indent=2,allow_nan=False))

if __name__=='__main__':main()
