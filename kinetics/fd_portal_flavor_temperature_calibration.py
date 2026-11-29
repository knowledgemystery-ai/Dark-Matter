"""Separate design conditioning from bias due to a miscalibrated bath temperature."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

from fd_portal_lepton_nullcline_cross import at_force,PositivePortal
from boost_axis_elastic_heat_reference import integrate,leptons

PIN='b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'


def run(source):
    b=source.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Known temperatures and eta inputs')
    a={(r['T_SM'],r['ratio']):r['solved']['number_eta'] for r in json.loads(gzip.decompress(b))['rows'] if r['ratio']!=1}
    points=[(.05,.8),(.6882487043,.8)]
    truth=np.array([.8,1.15,1.2]);out=[]
    for refined in (False,True):
        p=PositivePortal((13,36,26) if not refined else (17,44,32),tail=65. if not refined else 70.)
        def currents(T,D,eta):
            z,_=at_force(T,D,eta,p);h=[-integrate(T,D,eta,m,n=22 if not refined else 28,
                                                    cut=35. if not refined else 40.) for m in leptons]
            return np.stack((z[:,0],z[:,1]+h))
        def raw(mode='zero',dx=0.):
            q=[]
            for T,R in points:
                eta=a[T,R]
                q.append(currents(T*(1+dx if mode in ('visible','common') else 1),
                                  T*R*(1+dx if mode in ('dark','common') else 1),eta))
            return np.concatenate(q,axis=0)
        M=raw();norm=np.sum(abs(M),axis=1);A=M/norm[:,None];y=A@truth
        def solve(B):
            w=np.linalg.lstsq(B,y,rcond=None)[0]
            return w,B@w-y
        w0,r0=solve(A)
        if min(w0)<=0 or np.max(abs(w0-truth))>2e-12 or np.linalg.norm(r0)>2e-12:
            raise ArithmeticError('Unbiased exact synthetic weight recovery')
        cases=[]
        B=np.linalg.pinv(A)
        for mode in ('visible','dark','common'):
            h=1e-6;D=(raw(mode,h)-raw(mode,-h))/(2*h)/norm[:,None]
            derivative=-B@(D@truth)
            series=[]
            for x in (2e-6,.0001,.001,.01):
                pm=[raw(mode,sign*x)/norm[:,None] for sign in (-1,1)]
                res=[solve(i) for i in pm]
                pos=[nnls(A1,y) for A1 in pm]
                drift=(res[1][0]-res[0][0])/(2*x)
                if x==2e-6 and np.max(abs(drift-derivative)/np.maximum(abs(derivative),1.))>2e-4:
                    raise ArithmeticError('Independent first-order bias check')
                series.append(dict(magnitude=x,fit_weights=[v.tolist() for v,_ in res],
                      scaled_fit_residual_norms=[float(np.linalg.norm(r)) for _,r in res],
                      central_bias_derivative=drift.tolist(),nonnegative_fit_weights=[u.tolist() for u,_ in pos],
                      nonnegative_residual_norms=[float(v) for _,v in pos]))
            cases.append(dict(mode=mode,analytic_local_bias_derivative=derivative.tolist(),probes=series))
        out.append(dict(refined=refined,condition=float(np.linalg.cond(A)),unbiased=w0.tolist(),cases=cases))
    if max(abs(x-y)/max(abs(x),1.) for a,b in zip(out[0]['cases'],out[1]['cases'],strict=True)
           for x,y in zip(a['analytic_local_bias_derivative'],b['analytic_local_bias_derivative'],strict=True))>2e-5:
        raise ArithmeticError('Numerical refinement must resolve calibration bias')
    return dict(scope='Synthetic fixed-kernel prior with exact prescribed eta and row normalization, not a physical fit.',
                states=[list(x) for x in points],true_fixed_weights=truth.tolist(),tested=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
