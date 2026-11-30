"""Isolated native replay of the joined FRW checkpoint control, load, guard and write.
Usage: python audit_joined_frw_resume_boundary.py PATH_TO_PRODUCER
No physical solver, trajectory, or filesystem-atomicity test is performed.
"""
import ast
import copy
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import numpy as np
import scipy


def state_digest(x):
    return hashlib.sha256(np.asarray(x,dtype='<f8').tobytes()).hexdigest()


def extract(source):
    tree=ast.parse(source)
    run=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='run')
    i=next(i for i,n in enumerate(run.body) if isinstance(n,ast.Assign)
           and isinstance(n.targets[0],ast.Name) and n.targets[0].id=='C')
    guard=next(n for n in run.body if isinstance(n,ast.If) and
               ast.unparse(n.test)=='old is not None')
    loop=next(n for n in run.body if isinstance(n,ast.For) and ast.unparse(n.iter)=='range(begin, end)')
    writer=next(n for n in loop.body if isinstance(n,ast.If) and
                ast.unparse(n.test)=='checkpoint and (k % checkpoint_every == 0 or k == end)')
    helpers=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in
             {'checkpoint_digest','read_checkpoint','write_checkpoint','finite_json_number'}]
    blocks=[run.body[:i],[guard],[writer],helpers]
    def code(b): return compile(ast.Module(body=b,type_ignores=[]),'<producer>','exec')
    def signature(b):
        s='\n'.join(ast.get_source_segment(source,n) for n in b)
        h=2166136261
        for c in s.encode(): h=((h^c)*16777619)&0xffffffff
        return [len(s.encode()),format(h,'08x')]
    return [code(b) for b in blocks],[signature(b) for b in blocks]


def main(path):
    source=path.read_text()
    (pre,guard,writer,helpers),signatures=extract(source)
    with tempfile.TemporaryDirectory() as td:
        cwd=Path.cwd(); os.chdir(td)
        try:
            producer=Path(td)/'producer.py'; producer.write_text(source)
            archive=Path('results/early-pole-spectrum-fine-m06-2026-11-26.json.gz')
            archive.parent.mkdir(); archive.write_bytes(b'synthetic archive identity only')
            ck=Path('checkpoint.json')
            def atomic_write(path,payload): Path(path).write_text(json.dumps(payload,allow_nan=False,separators=(',',':')))
            env=dict(np=np,Path=Path,json=json,hashlib=hashlib,scipy_version=scipy.__version__,
                     atomic_write=atomic_write,state_digest=state_digest,__file__=str(producer))
            exec(helpers,env)
            def pre_env(resume=False,**overrides):
                v=dict(env,grid='fine',duration=2e-6,steps=5,expands=True,full_H=False,
                       projection='steps',checkpoint=str(ck),resume=resume,checkpoint_every=1,
                       progress_every=0,stop_after=None,clock_scale=1.,stable_energy_from_step=None)
                v.update(overrides); exec(pre,v); return v
            y0=np.array([0.2,0.1,0.3]); y=np.array([0.2,0.125,0.3]); C=SimpleNamespace(ns=np.array([0.1]),j0=1,n=1)
            initial=pre_env()
            physics=dict(initial['requested'],initial=state_digest(y0),edges=['fixture-edges'])
            initial.update(physics=physics,k=2,end=2,y=y,history=[.1,.11,.125],an=[{'rho_drift':2e-14},{'rho_drift':3e-14}],calls=22)
            exec(writer,initial); baseline=json.loads(ck.read_text())
            def reseal(p):
                if isinstance(p,dict) and 'checkpoint_digest' in env:
                    p['payload_sha256']=env['checkpoint_digest'](p)
                return p
            def verify(p,stop=None):
                ck.write_text(json.dumps(p))
                try:
                    v=pre_env(True,stop_after=stop)
                    v.update(physics=physics,y0=y0,C=C,end=5 if stop is None else stop)
                    exec(guard,v)
                    return True
                except (ValueError,TypeError,KeyError,OverflowError,FileNotFoundError): return False
            rows=[]
            def case(name,p,expected,stop=None): rows.append([name,expected,verify(p,stop)])
            def mutate(name,edit,expected=False,sealed=False):
                p=copy.deepcopy(baseline); edit(p)
                case(name,reseal(p) if sealed else p,expected)
            case('valid',baseline,True); case('equal_stop',baseline,True,2); case('later_stop',baseline,True,3)
            case('earlier_stop',baseline,False,1); case('reordered_fields',dict(reversed(list(baseline.items()))),True)
            case('null',None,False); case('empty',{},False)
            mutate('missing_payload_checksum',lambda p:p.pop('payload_sha256',None))
            mutate('changed_history',lambda p:p['history'].__setitem__(1,999.))
            mutate('changed_implicit',lambda p:p['implicit'][0].__setitem__('rho_drift',0.))
            mutate('changed_calls',lambda p:p.__setitem__('slow_rhs_calls',23))
            mutate('changed_calls_zero',lambda p:p.__setitem__('slow_rhs_calls',0),sealed=True)
            mutate('changed_calls_bool',lambda p:p.__setitem__('slow_rhs_calls',False),sealed=True)
            mutate('too_few_calls',lambda p:p.__setitem__('slow_rhs_calls',3),sealed=True)
            mutate('negative_calls',lambda p:p.__setitem__('slow_rhs_calls',-1),sealed=True)
            mutate('float_calls',lambda p:p.__setitem__('slow_rhs_calls',22.),sealed=True)
            mutate('initial_history',lambda p:p['history'].__setitem__(0,.2),sealed=True)
            mutate('terminal_history',lambda p:p['history'].__setitem__(-1,.2),sealed=True)
            mutate('short_history',lambda p:p['history'].pop(1),sealed=True)
            mutate('bool_history',lambda p:p['history'].__setitem__(1,True),sealed=True)
            mutate('nondict_implicit',lambda p:p['implicit'].__setitem__(0,42),sealed=True)
            mutate('dict_implicit',lambda p:p.__setitem__('implicit',{'a':1,'b':2}),sealed=True)
            mutate('short_implicit',lambda p:p['implicit'].pop(),sealed=True)
            mutate('changed_state',lambda p:p['state'].__setitem__(0,.25),sealed=True)
            mutate('changed_state_digest',lambda p:p.__setitem__('state_digest','a'*64),sealed=True)
            mutate('bad_shape',lambda p:p['state'].append(.1),sealed=True)
            mutate('bad_format',lambda p:p['physics'].__setitem__('format',True),sealed=True)
            mutate('float_step',lambda p:p.__setitem__('steps_done',2.),sealed=True)
            def one_step(p): p.update(steps_done=True,history=[.1,.125],implicit=[{}])
            mutate('bool_step',one_step,sealed=True)
            def zero_step(p): p.update(steps_done=0,state=y0.tolist(),state_digest=state_digest(y0),history=[.1],implicit=[],slow_rhs_calls=0)
            mutate('zero_step',zero_step,sealed=True)
            mutate('resealed_history_not_authentication',lambda p:p['history'].__setitem__(1,999.),True,True)
            mutate('resealed_implicit_not_authentication',lambda p:p['implicit'][0].__setitem__('rho_drift',0.),True,True)
            archive.write_bytes(b'changed archive'); case('archive_changed',baseline,False); archive.write_bytes(b'synthetic archive identity only')
            producer.write_text(source+'\n# changed source'); case('producer_changed',baseline,False); producer.write_text(source)
            ck.unlink()
            for name,args in [('fractional_steps',{'steps':2.5}),('bool_steps',{'steps':True}),
                              ('fractional_stop',{'stop_after':1.5}),('bool_stop',{'stop_after':True}),
                              ('fractional_switch',{'stable_energy_from_step':1.5}),('bool_switch',{'stable_energy_from_step':True}),
                              ('fractional_checkpoint_every',{'checkpoint_every':1.5}),('bool_checkpoint_every',{'checkpoint_every':True}),
                              ('fractional_progress_every',{'progress_every':.5}),('bool_progress_every',{'progress_every':False}),
                              ('inf_duration',{'duration':float('inf')}),('nan_duration',{'duration':float('nan')}),
                              ('zero_duration',{'duration':0.}),('zero_interval',{'checkpoint_every':0})]:
                try: pre_env(**args); ok=True
                except (ValueError,TypeError,KeyError,OverflowError): ok=False
                rows.append([name,False,ok])
            errors=[n for n,e,o in rows if e!=o]
            print(json.dumps(dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,
                                  signatures=signatures,total=len(rows),passed=len(rows)-len(errors),failed=errors,rows=rows),indent=2))
        finally: os.chdir(cwd)


if __name__=='__main__': main(Path(sys.argv[1]).resolve())
