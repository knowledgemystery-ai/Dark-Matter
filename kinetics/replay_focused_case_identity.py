"""Focused case label versus INI hierarchy/evolver; synthetic CLASS tables only."""
import argparse, ast, hashlib, json, re, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import scipy
from scipy.interpolate import PchipInterpolator

BASE='dfb536ee52c3fc2e04b96faaa0377182cd33e9ac'
FOCUS='kinetics/finite_cooling_focused_closure_reference.py'
DEP='kinetics/finite_cooling_pair_split_tracer_reference.py'
PREFIX='finite_cooling_pairmix_tracer_ratio5_s14'
ONE=PREFIX+'_sync'
NAMES=('m_ncdm','T_ncdm','deg_ncdm','use_ncdm_psd_files','ncdm_psd_filenames',
       'ncdm_quadrature_strategy','ncdm_maximum_q','ncdm_N_momentum_bins')


def load(source,dep):
    env=dict(np=np,re=re,PchipInterpolator=PchipInterpolator,PREFIX=PREFIX,ONE=ONE)
    for text,names,assignment in [(dep,{'fields','transfer','split_background'},False),
                                  (source,{'match','compare'},True)]:
        nodes=[n for n in ast.parse(text).body if
               (isinstance(n,ast.FunctionDef) and n.name in names) or
               (assignment and isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='LABELS' for t in n.targets))]
        if {n.name for n in nodes if isinstance(n,ast.FunctionDef)}!=names:raise RuntimeError('source incomplete')
        exec(compile(ast.Module(body=nodes,type_ignores=[]),'<pinned source>','exec'),env)
    return env['compare'],env['LABELS']


def tk(path,grid,ns):
    grid=np.array(grid,dtype=float)
    vals=np.column_stack([.9-.01*grid-.2*i for i in range(ns)])
    with path.open('w') as f:
        f.write('# Transfer functions at redshift z=20\n# 1:k (h/Mpc) 2:d_cdm '+' '.join(f'{3+i}:d_ncdm[{i}]' for i in range(ns))+'\n')
        np.savetxt(f,np.column_stack((grid,-np.ones(len(grid)),-vals)))


def fixture(path,labels,changes=(),explicit_default=False):
    tk(path/f'{ONE}_00_z3_tk.dat',[1,3,5,9,12],1)
    for key,name in labels.items():
        ns=2 if key.startswith(('split','duplicate')) else 1
        af='3' if '_off_' in key else '2'
        d=dict(zip(NAMES,('86','0.1','1','1','sample.psd','2','20','256')))
        if ns==2:d={k:v+','+v for k,v in d.items()}
        d.update(root=name+'_',N_ncdm=str(ns),omega_ncdm='1e-6,1e-6' if ns==2 else '2e-6',
                 l_max_ncdm='50' if key.endswith('50') else '36',ncdm_fluid_approximation=af,z_pk='20')
        if key.endswith('_rk'):d['evolver']='0'
        elif explicit_default:d['evolver']='1'
        for target,field,value in changes:
            if target==key:
                if value is None:d.pop(field,None)
                else:d[field]=value
        (path/f'{name}.ini').write_text(''.join(f'{k} = {v}\n' for k,v in d.items()))
        (path/f'{name}.log').write_text(''.join(f'evolving mode k={i+1}\n' for i in range(6))+('switch on ncdm fluid\n' if af=='2' else ''))
        tk(path/f'{name}_00_tk.dat',[.5,2,4,6,8,10],ns)
        if ns==2:(path/f'{name}_00_background.dat').write_text('# 1:z 2:(.)rho_ncdm[0] 3:(.)rho_ncdm[1]\n40 3 1\n20 3 1\n0 1 3\n')


def outcome(fn,path,request):
    try:
        result=fn(path,request)
        return {'kind':'finite','sha256':hashlib.sha256(json.dumps(result,allow_nan=False,sort_keys=True).encode()).hexdigest(),'result':result}
    except Exception as exc:return {'kind':type(exc).__name__,'message':str(exc)}


def main():
    p=argparse.ArgumentParser()
    for k in ('old','new','dependency'):p.add_argument('--'+k,type=Path)
    a=p.parse_args();root=Path(__file__).resolve().parent.parent
    prev=a.old.read_text() if a.old else subprocess.check_output(['git','show',BASE+':'+FOCUS],cwd=root,text=True)
    curr=a.new.read_text() if a.new else (root/FOCUS).read_text()
    dep=a.dependency.read_text() if a.dependency else (root/DEP).read_text()
    old,labels=load(prev,dep);new,labels2=load(curr,dep)
    if labels!=labels2:raise RuntimeError('label change')
    tests=[]
    for key in labels:
        for v in ('50' if not key.endswith('50') else '36','-1','0','bad',None):
            tests.append((key,'l_max_ncdm',v))
        for v in (('1','2','bad',None) if key.endswith('_rk') else ('0','2','bad')):
            tests.append((key,'evolver',v))
    negative=[];positive=[]
    for key,field,value in tests:
        with TemporaryDirectory() as tmp:
            path=Path(tmp);fixture(path,labels,[(key,field,value)])
            x=outcome(old,path,[key]);y=outcome(new,path,[key])
            if y['kind']!='ValueError':raise RuntimeError((key,field,value,x,y))
            negative.append(dict(case=key,field=field,value=value,old=x['kind'],old_row=x.get('result',{}).get('cases',[None])[0],new=y['kind'],reason=y['message']))
    controls=[[k] for k in labels]+[['joined_on_l36','joined_off_l36'],['joined_off_l36','joined_off_l50'],['joined_on_l36_rk','duplicate_on_l36_rk'],list(labels)]
    for explicit_default in (False,True):
        for request in controls:
            with TemporaryDirectory() as tmp:
                path=Path(tmp);fixture(path,labels,explicit_default=explicit_default)
                x=outcome(old,path,request);y=outcome(new,path,request)
                if x['kind']!='finite' or x!=y:raise RuntimeError((request,x,y))
                positive.append(dict(request=request,explicit_default=explicit_default,sha256=x['sha256']))
    print(json.dumps(dict(optimized=not __debug__,python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,
        adverse=len(negative),old_finite=sum(x['old']=='finite' for x in negative),candidate_refused=len(negative),
        valid_exact=len(positive),negative=negative,positive=positive),indent=2,allow_nan=False))

if __name__=='__main__':main()
