"""Synthetic admission controls for the exact split-ballistic reference.
Run with --module original or --module candidate, ordinary and optimized.
Only the Background class and mp constant are extracted dependencies.
"""
import argparse
import importlib
import json
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np


def replay(m, root):
    eos=root/'EOS.dat'
    np.savetxt(eos,[[0,3.91,3.36],[1e-13,3.91,3.36],[1e-9,3.91,3.36],[1e-3,10.75,10.75],[1e-2,10.75,10.75]])
    q=np.geomspace(.001,.2,400)
    taper=np.sin(np.pi*np.linspace(0,1,len(q)))**2
    p=np.exp(-q/.015)*taper; r=.3*np.exp(-q/.03)*taper
    def tables(name, arrays):
        paths=[]
        for i,arr in enumerate(arrays):
            f=root/f'{name}-{i}.dat'; np.savetxt(f,arr); paths.append(f)
        return paths
    def psds(name,j,p,r): return tables(name,[np.c_[q,F] for F in (j,p,r)])
    good=psds('good',p+r,p,r)
    cases=[]
    def test(name,files,accept=False,mutation=None):
        try:
            if mutation:
                with mutation: out=m.run(eos,files)
            else: out=m.run(eos,files)
            # CLI requires finite JSON; distinguish successful receipt from a direct API return.
            json.dumps(out,allow_nan=False)
            actual='accepted'; detail={'max_additivity':max(c['max_absolute_joined_minus_split'] for c in out['cases']), 'max_drift':max(c['max_refinement_drift'] for c in out['cases']), 'recoil_fraction':out['cases'][-1]['recoil_number_fraction']}
        except Exception as e:
            actual='rejected'; detail={'exception':type(e).__name__,'message':str(e).replace(str(root),'<tmp>')}
        cases.append({'name':name,'expected':'accepted' if accept else 'rejected','actual':actual,'pass':(actual=='accepted')==accept,'detail':detail})
    test('valid distinct shapes',good,True)
    test('valid same shape',psds('same',3*p,p,2*p),True)
    test('valid generator of paths',iter(good),True)
    # Homogeneous clipping lets obviously nonphysical input pass both source gates.
    neg=p.copy(); neg[100:150]*=-1
    test('negative raw occupation all roles',psds('neg',3*neg,neg,2*neg))
    test('four role inputs',psds('four',3*p,p,p)+[psds('extra',p,p,p)[0]])
    test('two role inputs',good[:2])
    test('zero retained spectrum',psds('zero',p,p,np.zeros_like(p)))
    test('nonfinite occupation',psds('nan',p,p,np.where(np.arange(len(q))==10,np.nan,r)))
    test('duplicate momentum',tables('dupe',[np.c_[q,p+r],np.c_[q,p],np.c_[np.r_[q[:20],q[19],q[21:]],r]]))
    test('nonpositive momentum',tables('badq',[np.c_[q,p+r],np.c_[q,p],np.c_[np.r_[0,q[1:]],r]]))
    test('three columns',tables('cols',[np.c_[q,p+r],np.c_[q,p],np.c_[q,r,r]]))
    test('one row',tables('row',[np.c_[q,p+r],np.c_[q,p],np.c_[q[:1],r[:1]]]))
    test('shape tilt fails existing additivity',psds('tilt',(p+r)*(1+q/.05),p,r))
    # Inject a kernel that is outside the existing range with identical roles.
    test('range gate mutation',good,mutation=patch.object(m.np,'sinc',lambda x:np.full_like(x,1.5)))
    # Keep each grid's result exactly additive and in range; only refinement fails.
    test('refinement gate mutation',good,mutation=patch.object(m.np,'sinc',lambda x:np.full_like(x,.9 if x.shape[0]==1800 else .8)))
    test('nonfinite displacement mutation',good,mutation=patch.object(m.Background,'streams',lambda self,q,*a:np.full_like(q,np.nan)))
    test('negative displacement mutation',good,mutation=patch.object(m.Background,'streams',lambda self,q,*a:-np.ones_like(q)))
    return cases

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--module',required=True);a=p.parse_args()
    with tempfile.TemporaryDirectory() as d: rows=replay(importlib.import_module(a.module),Path(d))
    out={'module':a.module,'optimized':not __debug__,'passed':sum(x['pass'] for x in rows),'failed':sum(not x['pass'] for x in rows),'cases':rows}
    print(json.dumps(out,indent=2,allow_nan=False));raise SystemExit(int(out['failed']!=0))
