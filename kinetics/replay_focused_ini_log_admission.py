"""Synthetic differential of focused compare's INI pair and existing log gates.
Run with python -W error and python -O -W error from the correction checkout.
Offline: --old old.py --new new.py --dependency dependency.py.
No native CLASS, log authenticity, distinct-mode coverage or historical claim.
"""
import argparse, ast, hashlib, json, re, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import scipy
from scipy.interpolate import PchipInterpolator

BASE='29ced6c2233d3dd4034c585a68761569c6516d38'
FOCUS='kinetics/finite_cooling_focused_closure_reference.py'
DEP='kinetics/finite_cooling_pair_split_tracer_reference.py'
PREFIX='finite_cooling_pairmix_tracer_ratio5_s14'
ONE=PREFIX+'_sync'
NAMES=('m_ncdm','T_ncdm','deg_ncdm','use_ncdm_psd_files','ncdm_psd_filenames',
       'ncdm_quadrature_strategy','ncdm_maximum_q','ncdm_N_momentum_bins')
A,B,C,D,E,F,G,H=('joined_on_l36','joined_off_l36','joined_off_l50','split_off_l36',
                  'split_off_l36_rk','duplicate_on_l36','duplicate_on_l36_rk','joined_on_l36_rk')


def load(source,dep):
    env=dict(np=np,re=re,PchipInterpolator=PchipInterpolator,PREFIX=PREFIX,ONE=ONE)
    for text,names,assignment in [(dep,{'fields','indices','transfer','split_background'},False),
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


def fixture(path,labels,changes=(),logs=()):
    tk(path/f'{ONE}_00_z3_tk.dat',[1,3,5,9,12],1)
    config={}; log={}
    for key,name in labels.items():
        ns=2 if key.startswith(('split','duplicate')) else 1
        af='3' if '_off_' in key else '2'
        d=dict(zip(NAMES,('86','0.1','1','1','sample.psd','2','20','256')))
        if ns==2:d={k:v+','+v for k,v in d.items()}
        d.update(root=name+'_',N_ncdm=str(ns),omega_ncdm='1e-6,1e-6' if ns==2 else '2e-6',
                 l_max_ncdm='50' if key.endswith('50') else '36',ncdm_fluid_approximation=af,
                 z_pk='20',evolver='0' if key.endswith('_rk') else '1')
        config[key]=d
        log[key]=''.join(f'evolving mode k={i+1}\n' for i in range(6))+('switch on ncdm fluid\n' if af=='2' else '')
        tk(path/f'{name}_00_tk.dat',[.5,2,4,6,8,10],ns)
        if ns==2:(path/f'{name}_00_background.dat').write_text('# 1:z 2:(.)rho_ncdm[0] 3:(.)rho_ncdm[1]\n40 3 1\n20 3 1\n0 1 3\n')
    for key,field,value in changes:
        if value is None:config[key].pop(field)
        else:config[key][field]=value
    for key,value in logs:log[key]=value
    for key,name in labels.items():
        (path/f'{name}.ini').write_text(''.join(f'{k} = {v}\n' for k,v in config[key].items()))
        (path/f'{name}.log').write_text(log[key])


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
    def add(name,request,changes=(),logs=()):tests.append((name,request,changes,logs))
    add('on_off_extra_change',[A,B],[(B,'z_pk','19')])
    add('on_off_extra_key',[A,B],[(B,'extra','1')])
    add('on_off_missing_key',[A,B],[(B,'m_ncdm',None)])
    add('on_off_same_root',[A,B],[(B,'root',labels[A]+'_')])
    add('lmax_unchanged',[B,C],[(C,'l_max_ncdm','36')])
    add('lmax_unmatched_mass',[B,C],[(C,'m_ncdm','87')])
    add('dup_wrong_N',[H,G],[(G,'N_ncdm','1')])
    add('dup_missing_key',[H,G],[(G,'m_ncdm',None)])
    add('dup_both_missing_root',[H,G],[(H,'root',None),(G,'root',None)])
    add('dup_unmatched_fixed',[H,G],[(G,'z_pk','19')])
    for field in NAMES:add('dup_mismatch_'+field,[H,G],[(G,field,'bad,bad')])
    for label,value in [('one','1e-6'),('three','1e-6,1e-6,1e-6'),('unequal','1e-6,1.1e-6'),
                        ('empty',''),('zero','0,0'),('nan','nan,nan'),('inf','inf,inf'),('missing',None)]:
        add('dup_density_'+label,[H,G],[(G,'omega_ncdm',value)])
    add('dup_negative_pair',[H,G],[(H,'omega_ncdm','-2e-6'),(G,'omega_ncdm','-1e-6,-1e-6')])
    add('dup_zero_joined',[H,G],[(H,'omega_ncdm','0')])
    add('dup_nan_joined',[H,G],[(H,'omega_ncdm','nan')])
    modes=lambda n:''.join(f'evolving mode k={i+1}\n' for i in range(n))
    add('on_missing_switch',[A],logs=[(A,modes(6))])
    add('off_unexpected_switch',[B],logs=[(B,modes(6)+'switch on ncdm fluid\n')])
    add('log_five',[B],logs=[(B,modes(5))])
    add('log_seven',[A],logs=[(A,modes(7)+'switch on ncdm fluid\n')])
    add('on_wrong_ini',[A],[(A,'ncdm_fluid_approximation','3')])
    add('off_wrong_ini',[B],[(B,'ncdm_fluid_approximation','2')])
    add('missing_ini_switch',[A],[(A,'ncdm_fluid_approximation',None)])
    negative=[];positive=[]
    for name,request,changes,logs in tests:
        with TemporaryDirectory() as tmp:
            path=Path(tmp);fixture(path,labels,changes,logs)
            x=outcome(old,path,request);y=outcome(new,path,request)
            if y['kind']!='ValueError':raise RuntimeError((name,x,y))
            negative.append(dict(case=name,old=x['kind'],new=y['kind'],reason=y['message']))
    controls=[(key,[key],()) for key in labels]+[('on_off',[A,B],()),('lmax',[B,C],()),('duplicate',[H,G],()),('all',list(labels),()),
        ('half_rounding',[H,G],[(G,'omega_ncdm','1.000000000000001e-6,9.99999999999999e-7')]),
        ('tiny_positive',[H,G],[(H,'omega_ncdm','2e-200'),(G,'omega_ncdm','1e-200,1e-200')]),
        ('large_positive',[H,G],[(H,'omega_ncdm','2e200'),(G,'omega_ncdm','1e200,1e200')])]
    for name,request,changes in controls:
        with TemporaryDirectory() as tmp:
            path=Path(tmp);fixture(path,labels,changes)
            x=outcome(old,path,request);y=outcome(new,path,request)
            if x['kind']!='finite' or x!=y:raise RuntimeError((name,x,y))
            positive.append(dict(case=name,sha256=x['sha256']))
    print(json.dumps(dict(optimized=not __debug__,python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,
        adverse=len(negative),old_finite=sum(x['old']=='finite' for x in negative),candidate_refused=len(negative),
        valid_exact=len(positive),negative=negative,positive=positive),indent=2,allow_nan=False))

if __name__=='__main__':main()
