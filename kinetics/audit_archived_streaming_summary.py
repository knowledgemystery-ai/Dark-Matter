"""Isolated exact-source replay: Background and summarize, not native archive inputs."""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import warnings

import numpy as np
import scipy
from scipy import constants
from scipy.interpolate import PchipInterpolator
from scipy.special import roots_legendre


def load(path):
    raw=Path(path).read_bytes()
    blob=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
    tree=ast.parse(raw)
    nodes=[n for n in tree.body if isinstance(n,(ast.ClassDef,ast.FunctionDef)) and n.name in ("Background","summarize")]
    assert len(nodes)==2
    ns=dict(np=np,constants=constants,PchipInterpolator=PchipInterpolator,roots_legendre=roots_legendre)
    exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),"exec"),ns)
    return ns["Background"],ns["summarize"],blob


def run(path):
    Background,summarize,blob=load(path)
    cases=[]
    with tempfile.TemporaryDirectory() as d:
        table=Path(d)/"eos.dat"
        np.savetxt(table,[[0,3.91,3.36],[1e-9,3.91,3.36],[1e-3,10.75,10.75],[.1,17.25,17.25]])
        bg=Background(table)
        ai=bg.scale(.05)
        mass=86e-9
        p=np.array([.01,.02,.04]); w=np.array([1.,2.,3.])*1e-9
        def trial(name,valid,pp=p,ww=w,bb=bg,aaa=ai,mm=mass,order=7):
            with warnings.catch_warnings(record=True) as warns:
                warnings.simplefilter("always")
                try:
                    result=summarize(bb,pp,ww,aaa,mm,order)
                    try:
                        payload=json.dumps(result,sort_keys=True,allow_nan=False,default=lambda x:x.item())
                        status="finite"
                    except (ValueError,TypeError):
                        payload=str(result);status="nonfinite_or_unserializable"
                    exc=None
                except Exception as e:
                    status="rejected";payload=None;exc=type(e).__name__+": "+str(e)
            cases.append(dict(name=name,expected="finite" if valid else "rejected",status=status,
                              pass_case=(status=="finite" if valid else status=="rejected"),
                              payload=payload,exception=exc,warning_types=[x.category.__name__ for x in warns]))
        trial("ordinary",True)
        trial("zero_weight",True,ww=np.array([0.,2.,3.])*1e-9)
        trial("interior_zero_weight",True,ww=np.array([1.,0.,3.])*1e-9)
        trial("zero_momentum",True,pp=np.array([0.,.02,.04]))
        trial("singleton",True,pp=p[1:2],ww=w[1:2])
        trial("duplicate_momentum",True,pp=np.array([.01,.01,.04]))
        trial("rescaled_weights",True,ww=w*1e6)
        trial("float32",True,pp=p.astype(np.float32),ww=w.astype(np.float32))
        trial("negative_weight",False,ww=np.array([2.,-.1,2.])*1e-9)
        trial("negative_total",False,ww=-w)
        trial("zero_total",False,ww=np.zeros(3))
        trial("cancelled_total",False,ww=np.array([1.,-2.,1.]))
        trial("overflow_total",False,ww=np.full(3,1e308))
        trial("nan_weight",False,ww=np.array([1.,np.nan,2.]))
        trial("inf_weight",False,ww=np.array([1.,np.inf,2.]))
        trial("bool_weights",False,ww=np.array([True,True,False]))
        trial("negative_momentum",False,pp=np.array([-.01,.02,.04]))
        trial("nan_momentum",False,pp=np.array([.01,np.nan,.04]))
        trial("unsorted_momentum",False,pp=p[::-1])
        trial("misaligned",False,ww=w[:2])
        trial("empty",False,pp=p[:0],ww=w[:0])
        trial("matrix_weights",False,ww=w[:,None])
        trial("invalid_mass",False,mm=-mass)
        trial("invalid_epoch",False,aaa=-ai)
        trial("invalid_order",False,order=0)
        # Adversarial injection isolates existing gates; not a native Background failure.
        for name,dist in [("decreasing_distance",np.array([1.,3.,2.])),("negative_distance",np.array([-1.,2.,3.])),("nan_distance",np.array([1.,2.,np.nan]))]:
            other=Background(table);other.streams=lambda *args,dist=dist:dist
            trial(name,False,bb=other)
        other=Background(table);other.scale=lambda _:1.01
        trial("anchor_above_one",False,bb=other)
        other=Background(table);other.scale=lambda _:np.nan
        trial("nonfinite_anchor",False,bb=other)
        other=Background(table);other.streams=lambda *args:np.array([1.,2.,3.])
        trial("overflow_momentum_square",False,pp=np.array([1e190,2e190,3e190]),bb=other)
    return dict(source_blob=blob,optimized=not __debug__,python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,passed=sum(c["pass_case"] for c in cases),total=len(cases),cases=cases)


if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("source");args=parser.parse_args()
    out=run(args.source)
    print(json.dumps(out,indent=2,allow_nan=False))
    sys.exit(0 if out["passed"]==out["total"] else 1)
