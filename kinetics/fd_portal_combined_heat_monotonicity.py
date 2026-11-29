"""Analytic eta derivatives of time- and spacelike heat at fixed bath temperatures."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from boost_axis_elastic_heat_reference import integrate as elastic, leptons
from fd_portal_differential_reciprocity_reference import PositivePortal, integrate as timelike

PIN = 'b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'


def currents(T,D,e,refined=False):
    q = PositivePortal((17,44,32) if refined else (13,36,26),
                       tail=70. if refined else 65.)
    f,j,_,_ = timelike(q,T,2*e,1.-T/D)
    n, limit = (28,40.) if refined else (22,35.)
    H,dH = -np.sum([elastic(T,D,e,m,n=n,cut=limit,return_eta_tangent=True)
                    for m in leptons],axis=0)
    return np.array([T*f[1],H,2*T*j[1,0],dH])


def tag(z):
    if abs(z[3])>abs(z[1])*(1.+8e-15) or z[2]<=0.:
        raise ArithmeticError('Pointwise occupation tangent bound')
    sq = max(abs(z[0])+abs(z[1]),1e-290)
    ds = max(abs(z[2])+abs(z[3]),1e-290)
    return dict(partial_heat=z[:2].tolist(),partial_eta_derivative=z[2:].tolist(),
                normalized_total=float(sum(z[:2])/sq),
                normalized_derivative=float(sum(z[2:])/ds),
                elastic_log_abs_heat_eta_derivative=float(z[3]/z[1]))


def run(source):
    b=source.read_bytes()
    if sha256(b).hexdigest()!=PIN:
        raise ValueError('Expected exact original nullcline states')
    prior={(r['T_SM'],r['ratio']):r['solved']['combined_heat_eta']
           for r in json.loads(gzip.decompress(b))['rows'] if 'solved' in r}
    scan=[]
    for T in (.015,.05,.1,.3,.6882487043):
        for r in (.35,.6,.8,1.2,1.6):
            D=T*r
            p=[]
            nodes=(-4.,-2.,0.,2.,4.,6.,9.)
            for e in nodes:
                y=currents(T,D,e)
                p.append(dict(eta=e,**tag(y)))
            ys=[p0['normalized_derivative'] for p0 in p]
            i=int(np.argmin(ys))
            e=nodes[i]
            y=currents(T,D,e)
            z=currents(T,D,e,True)
            diff=abs(z-y)/np.repeat([abs(z[0])+abs(z[1]),abs(z[2])+abs(z[3])],2)
            # The dilute corner has almost constant timelike Q but a small
            # nonzero tangent, making an overly small step noise-sensitive.
            h=1.e-3
            f=[currents(T,D,e+i*h,True)[:2] for i in (-2,-1,1,2)]
            finite=(f[0]-8*f[1]+8*f[2]-f[3])/(12*h)
            err=float(max(abs(finite-z[2:]))/(abs(z[2])+abs(z[3])))
            if err>1e-6 or max(diff)>5e-5:
                raise ArithmeticError(('Analytic derivative or mesh control unresolved',T,r,e,err,diff))
            out=dict(T=T,ratio=r,mesh_difference_at_minimum=diff.tolist(),
                fine_minimum=dict(eta=e,analytic_to_finite_difference=err,**tag(z)),rows=p)
            if (T,r) in prior:
                h=prior[T,r]
                v=currents(T,D,h,True)
                out['near_archived_heat_null']=dict(eta=h,**tag(v))
            crossings=[]
            for a,b0 in zip(nodes[:-1],nodes[1:],strict=True):
                ia=nodes.index(a)
                if ys[ia]*ys[ia+1]<0.:
                    def slope(e):
                        v=currents(T,D,e,True)
                        return sum(v[2:])/(abs(v[2])+abs(v[3]))
                    if slope(a)*slope(b0)>=0:
                        raise ArithmeticError('Stationary bracket changes across orders')
                    sz=brentq(slope,a,b0,xtol=3e-12)
                    if abs(slope(sz))>1e-8:
                        raise ArithmeticError('Stationary crossing unresolved')
                    crossings.append(dict(bracket=[a,b0],eta=sz,**tag(currents(T,D,sz,True))))
            out['stationary_points']=crossings
            scan.append(out)
    return dict(scope='Fixed bath temperatures in the finite FD vacuum lepton benchmark. A finite scan, not global proof of zero counts.',
                archive_sha256=PIN,rows=scan)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    print(json.dumps(run(p.parse_args().source),indent=2,allow_nan=False))
