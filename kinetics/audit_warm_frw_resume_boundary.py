"""Run actual checkpoint load, guards, and writer as extracted source slices.
Usage: python test_resume_boundary.py PATH_TO_FRW_SOURCE
No physical solver or imported dependency beyond NumPy is run.
"""
import copy
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import textwrap
import numpy as np

source=Path(sys.argv[1]).read_text()
def slice_between(a,b):
    return source[source.index(a):source.index(b,source.index(a))]
helper=slice_between('def _checkpoint_digest(', 'def run(') if 'def _checkpoint_digest(' in source else ''
load=slice_between('    if checkpoint_every<1', '    physics=None')
top=slice_between('    results=[] if old', '    with gzip.open(bundle')
inner=slice_between("        if old is not None and old['arm']==arm:", '        def solver(')
patched=bool(helper)

def state_digest(x):
    return hashlib.sha256(np.asarray(x,dtype='<f8').tobytes()).hexdigest()

def make_env(path,arm=1,k=1,stop_after=None):
    z0=np.array([1.,2.,0.,0.]); z=z0.copy();z[1]=2.125
    implicit=[dict(h=.25,entropy_gain=.01,rho_drift=2e-14) for _ in range(k)]
    out=[]
    def atomic_write(path,value):
        Path(path).write_text(json.dumps(value,allow_nan=False,separators=(',',':')))
        out.append(value)
    env=dict(np=np,hashlib=hashlib,json=json,Path=Path,state_digest=state_digest,
        atomic_write=atomic_write,checkpoint=str(path),checkpoint_every=1,panels=3,
        resume=True,stop_after=stop_after,old=None,arm=arm,z0=z0,z=z,begin=0,
        implicit=implicit,work_max=1e-14,physics={'format':2 if patched else 1,'bundle_sha':'held'},
        results=[dict(warm_active=False,cold_gain=.125,warm_gain=0.,initial_count_rates=[.5,0.])] if arm else [])
    exec(helper,env)
    exec(textwrap.dedent(inner),env)
    env['save'](k)
    return env,json.loads(Path(path).read_text())

def run_case(path,mutate=None,arm=1,k=1,stop_after=None,reseal=False):
    env,record=make_env(path,arm,k,stop_after)
    if mutate is not None: record=mutate(record)
    if reseal and patched and isinstance(record,dict):
        record['checkpoint_digest']=env['_checkpoint_digest'](record)
    Path(path).write_text(json.dumps(record,allow_nan=True))
    exec(textwrap.dedent(load),env)
    exec(textwrap.dedent(top),env)
    exec(textwrap.dedent(inner),env)
    return env

def change(path,value):
    def mutate(x):
        obj=x
        for name in path[:-1]: obj=obj[name]
        obj[path[-1]]=value
        return x
    return mutate

def erase(key):
    def mutate(x): x.pop(key,None);return x
    return mutate

cases=[
 ('valid-arm0-first',True,dict(arm=0,k=1)),('valid-arm0-final',True,dict(arm=0,k=3)),
 ('valid-arm1-first',True,dict(arm=1,k=1)),('valid-arm1-final',True,dict(arm=1,k=3)),
 ('valid-strictly-future-stop',True,dict(stop_after=5)),
 ('completed-cold-gain',False,dict(mutate=change(['finished_arms',0,'cold_gain'],9.))),
 ('completed-warm-gain',False,dict(mutate=change(['finished_arms',0,'warm_gain'],9.))),
 ('completed-initial-warm-rate',False,dict(mutate=change(['finished_arms',0,'initial_count_rates',1],9.))),
 ('completed-arm-label',False,dict(mutate=change(['finished_arms',0,'warm_active'],True))),
 ('implicit-drift',False,dict(mutate=change(['implicit',0,'rho_drift'],0.))),
 ('implicit-entropy',False,dict(mutate=change(['implicit',0,'entropy_gain'],0.))),
 ('implicit-duration',False,dict(mutate=change(['implicit',0,'h'],.5))),
 ('maximum-work',False,dict(mutate=change(['maximum_decay_work'],0.))),
 ('state-mutated',False,dict(mutate=change(['state',1],9.))),
 ('state-digest-mutated',False,dict(mutate=change(['state_digest'],'x'))),
 ('missing-envelope-digest',False,dict(mutate=erase('checkpoint_digest'))),
 ('bad-envelope-digest',False,dict(mutate=change(['checkpoint_digest'],'x'))),
 ('null-record',False,dict(mutate=lambda x:None)),
 ('empty-record',False,dict(mutate=lambda x:{})),
 ('nonfinite-implicit',False,dict(mutate=change(['implicit',0,'rho_drift'],float('nan')))),
 ('legacy-format',False,dict(mutate=change(['physics','format'],1),reseal=True)),
 ('resealed-float-arm',False,dict(mutate=change(['arm'],1.),reseal=True)),
 ('resealed-bool-arm',False,dict(mutate=change(['arm'],True),reseal=True)),
 ('resealed-float-step',False,dict(mutate=change(['arm_step'],1.),reseal=True)),
 ('resealed-bool-step',False,dict(mutate=change(['arm_step'],True),reseal=True)),
 ('resealed-float-global',False,dict(mutate=change(['global_steps_done'],4.),reseal=True)),
 ('resealed-wrong-arm-label',False,dict(mutate=change(['finished_arms',0,'warm_active'],True),reseal=True)),
 ('resealed-implicit-nondict',False,dict(mutate=change(['implicit',0],0),reseal=True)),
 ('resealed-negative-work',False,dict(mutate=change(['maximum_decay_work'],-1.),reseal=True)),
 ('resealed-excess-work',False,dict(mutate=change(['maximum_decay_work'],1.),reseal=True)),
 ('resealed-zero-step',False,dict(k=0)),
 ('stop-at-saved-step',False,dict(stop_after=4)),
 ('stop-before-saved-step',False,dict(stop_after=3)),
 ('fractional-stop',False,dict(stop_after=4.5)),
]

out=[]
with tempfile.TemporaryDirectory() as d:
    for name,expected,kwargs in cases:
        try:
            result=run_case(Path(d)/'checkpoint.json',**kwargs)
            accepted=True; error=None
        except (ValueError,KeyError,TypeError,AttributeError,IndexError) as exc:
            accepted=False; error=type(exc).__name__+': '+str(exc)
        out.append(dict(name=name,expected_accept=expected,accepted=accepted,pass_=expected==accepted,error=error))
print(json.dumps(dict(patched=patched,cases=out,passed=sum(x['pass_'] for x in out),total=len(out)),indent=2))
if patched and not all(x['pass_'] for x in out): raise SystemExit(1)
