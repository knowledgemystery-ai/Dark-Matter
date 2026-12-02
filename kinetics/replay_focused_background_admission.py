"""Differential synthetic CLASS-format focused background admission check.

Run from correction checkout: python -W error kinetics/replay_focused_background_admission.py
Repeat with python -O -W error. Offline: --old old.py --new new.py --dependency dependency.py.
No CLASS solver or historical receipt is tested.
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
import scipy

BASE='4c46b5aad38a64df9b2b2056f99539e2eda6455f'
FOCUS='kinetics/finite_cooling_focused_closure_reference.py'
DEP='kinetics/finite_cooling_pair_split_tracer_reference.py'
PREFIX='finite_cooling_pairmix_tracer_ratio5_s14'
ONE=PREFIX+'_sync'
LABELS={'split_off_l36':PREFIX+'_split_nfaoff_focus_sync','duplicate_on_l36':PREFIX+'_duplicate_on_l36_focus_sync','joined_on_l36':PREFIX+'_nfaon_l36_focus_sync'}
S,D,J=LABELS
W=[1.,3.,5.,9.,12.]; G=[.5,2.,4.,6.,8.,10.]
HEADER='# 1:z 2:(.)rho_ncdm[0] 3:(.)rho_ncdm[1]\n'


def extract(source,names):
    tree=ast.parse(source)
    found=[node for node in tree.body if isinstance(node,ast.FunctionDef) and node.name in names]
    if {node.name for node in found}!=set(names):raise RuntimeError('missing source functions')
    exec(compile(ast.Module(body=found,type_ignores=[]),'<source excerpts>','exec'),globals())


def tk(path,grid,ns=1,constant=None):
    grid=np.asarray(grid,dtype=float)
    values=np.column_stack([.9-.01*grid-.2*i for i in range(ns)]) if constant is None else np.full((len(grid),ns),constant)
    header='# Transfer functions at redshift z=20\n# 1:k (h/Mpc) 2:d_cdm '+' '.join(f'{3+i}:d_ncdm[{i}]' for i in range(ns))+'\n'
    with path.open('w') as f:
        f.write(header);np.savetxt(f,np.column_stack((grid,-np.ones(len(grid)),-values)))


def fixture(path,key,background,wide_value=None,focus_value=None):
    name=LABELS[key];n=1 if key==J else 2
    tk(path/f'{ONE}_00_z3_tk.dat',W,constant=wide_value)
    tk(path/f'{name}_00_tk.dat',G,n,constant=focus_value)
    af=3 if '_off_' in key else 2
    (path/f'{name}.log').write_text('evolving mode k=1\n'*6+('switch on ncdm fluid\n' if af==2 else ''))
    (path/f'{name}.ini').write_text(f'l_max_ncdm = 36\nncdm_fluid_approximation = {af}\n')
    (path/f'{name}_00_background.dat').write_text(background)


def outcome(fn,path,request):
    try:
        result=fn(path,request)
        try:return {'kind':'finite','result':json.loads(json.dumps(result,allow_nan=False))}
        except ValueError:return {'kind':'nonfinite'}
    except Exception as e:return {'kind':type(e).__name__,'message':str(e)}


def main():
    p=argparse.ArgumentParser()
    for k in ('old','new','dependency'):p.add_argument('--'+k,type=Path)
    a=p.parse_args();root=Path(__file__).resolve().parent.parent
    prev=a.old.read_text() if a.old else subprocess.check_output(['git','show',BASE+':'+FOCUS],cwd=root,text=True)
    curr=a.new.read_text() if a.new else (root/FOCUS).read_text()
    dep=a.dependency.read_text() if a.dependency else (root/DEP).read_text()
    extract(dep,('fields','indices','split_background','transfer'))
    extract(prev,('match','compare'));old=compare
    extract(curr,('compare',));new=compare
    malformed={
        'upper_clamp':HEADER+'10 3 1\n5 2 2\n0 1 3\n',
        'lower_clamp':HEADER+'50 3 1\n40 2 2\n30 1 3\n',
        'missing_present':HEADER+'40 3 1\n20 3 1\n5 3 1\n',
        'ascending':HEADER+'0 1 3\n20 2 2\n40 3 1\n',
        'unordered':HEADER+'40 3 1\n10 1 3\n20 2 2\n0 1 3\n',
        'duplicate_redshift':HEADER+'40 3 1\n20 1 3\n20 3 1\n0 1 3\n',
        'negative_density_0':HEADER+'40 3 1\n20 -1 3\n0 1 3\n',
        'negative_density_1':HEADER+'40 3 1\n20 3 -1\n0 1 3\n',
        'zero_density_0':HEADER+'40 3 1\n20 0 3\n0 1 3\n',
        'zero_density_1':HEADER+'40 3 1\n20 3 0\n0 1 3\n',
        'zero_total':HEADER+'40 3 1\n20 -1 1\n0 1 3\n',
        'overflow_total':HEADER+'40 3 1\n20 1e308 1e308\n0 1 3\n',
        'underflow_fraction':HEADER+'40 3 1\n20 1e300 1e-300\n0 1 3\n',
        'rounds_to_one':HEADER+'40 3 1\n20 1e-300 1e300\n0 1 3\n',
        'nan_unselected':HEADER+'40 nan 1\n20 3 1\n0 1 3\n',
        'inf_unselected':HEADER+'40 inf 1\n20 3 1\n0 1 3\n',
        'invalid_z':HEADER+'40 3 1\n20 3 1\n-1 1 3\n',
        'duplicate_label':'# 1:z 2:(.)rho_ncdm[0] 3:(.)rho_ncdm[1] 4:(.)rho_ncdm[1]\n40 3 1 2\n20 3 1 2\n0 1 3 2\n',
        'duplicate_index':'# 1:z 2:(.)rho_ncdm[0] 2:(.)rho_ncdm[1]\n40 3 1\n20 3 1\n0 1 3\n',
        'extra_species':'# 1:z 2:(.)rho_ncdm[0] 3:(.)rho_ncdm[1] 4:(.)rho_ncdm[2]\n40 3 1 2\n20 3 1 2\n0 1 3 2\n',
        'extra_unlabeled_column':HEADER+'40 3 1 2\n20 3 1 2\n0 1 3 2\n',
        'ambiguous_header':HEADER+HEADER+'40 3 1\n20 3 1\n0 1 3\n',
        'one_row':HEADER+'20 3 1\n',
        'missing_species':'# 1:z 2:(.)rho_ncdm[0] 3:rho_other\n40 3 1\n20 3 1\n0 1 3\n',
    }
    valid={
        'exact_z20':HEADER+'40 3 1\n20 3 1\n0 1 3\n',
        'interpolated_z20':HEADER+'40 3 1\n15 2 2\n0 1 3\n',
        'endpoint_z20':HEADER+'20 3 1\n0 1 3\n',
        'reordered_species':'# 1:(.)rho_ncdm[1] 2:z 3:(.)rho_ncdm[0]\n1 40 3\n1 20 3\n3 0 1\n',
        'extra_background':'# 1:z 2:(.)rho_ncdm[0] 3:(.)rho_ncdm[1] 4:proper time\n40 3 1 1\n20 3 1 2\n0 1 3 3\n',
        'tiny_representable_fraction':HEADER+'40 3 1e-200\n20 3 1e-200\n0 1 1e-200\n',
        'future_row':HEADER+'40 3 1\n20 3 1\n0 1 3\n-.5 1 3\n',
    }
    adverse=[];positive=[]
    for key in (S,D):
        for case,bg in malformed.items():
            with TemporaryDirectory() as tmp:
                path=Path(tmp);fixture(path,key,bg)
                x=outcome(old,path,[key]);y=outcome(new,path,[key])
                if y['kind']!='ValueError':raise RuntimeError((case,key,y))
                adverse.append({'case':case,'key':key,'old':x,'new':y})
        for case,bg in valid.items():
            with TemporaryDirectory() as tmp:
                path=Path(tmp);fixture(path,key,bg)
                x=outcome(old,path,[key]);y=outcome(new,path,[key])
                if x['kind']!='finite' or x!=y:raise RuntimeError((case,key,x,y))
                positive.append({'case':case,'key':key,'exact':True,'result':x['result']})
    for key in (S,D,J):
        with TemporaryDirectory() as tmp:
            path=Path(tmp);fixture(path,key,valid['exact_z20'],wide_value=-1e308,focus_value=1e308)
            x=outcome(old,path,[key]);y=outcome(new,path,[key])
            if y['kind']!='ValueError' or 'nonfinite derived' not in y.get('message',''):raise RuntimeError((key,x,y))
            adverse.append({'case':'overflow_difference','key':key,'old':x,'new':y})
    with TemporaryDirectory() as tmp:
        path=Path(tmp);fixture(path,J,'')
        x=outcome(old,path,[J]);y=outcome(new,path,[J])
        if x['kind']!='finite' or x!=y:raise RuntimeError((x,y))
        positive.append({'case':'joined_no_background_needed','key':J,'exact':True,'result':x['result']})
    print(json.dumps({'optimized':not __debug__,'numpy':np.__version__,'scipy':scipy.__version__,'adverse':len(adverse),'old_finite':sum(x['old']['kind']=='finite' for x in adverse),'candidate_refused':len(adverse),'valid_exact':len(positive),'negative':adverse,'positive':positive},indent=2,allow_nan=False))

if __name__=='__main__':main()
