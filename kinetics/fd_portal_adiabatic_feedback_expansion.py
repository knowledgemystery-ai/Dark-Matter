"""Isolate weak-feedback terms in a comoving invariant chart from an exact restart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander, legint, legval
from scipy.optimize import brentq, root

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel

PIN = '1b1b18a5f48cbfffafc955279f641f8300e2f09c0e6ec754dc01d8c84e9e4d8f'
ONE = np.ones(3)


def local_integral_nodes(order):
    g, w = leggauss(order)
    eye = np.eye(order)
    cv = np.linalg.solve(legvander(g,order-1), eye)
    antiderivative = np.column_stack([legint(cv[:,i]) for i in range(order)])
    B = np.array([[legval(x,antiderivative[:,i])-legval(-1.,antiderivative[:,i])
                   for i in range(order)] for x in g])
    if np.max(abs(B@np.ones(order)-(1+g)))>5e-14:
        raise ArithmeticError('Constant exactly integrated at collocation nodes')
    return g,w,B


def run(eos, reference):
    raw = reference.read_bytes()
    if sha256(raw).hexdigest()!= PIN or sha256(eos.read_bytes()).hexdigest()!=EOS:
        raise ValueError('Need exact collision-off and live reference, and its EOS')
    a = json.loads(raw)
    points = np.asarray(a['live'])
    x = points[:,0]
    begin = points[0,1:4]
    ts, eta, ld = begin
    sm = StandardModel(eos)
    outputs=[]
    for refine in (False,True):
        model=CombinedExpansion(sm,PositivePortal((17,44,32) if refine else (13,36,26)),
                                168 if refine else 112)
        d0=model.bath((eta,ld))
        scale=np.array([d0['n'],d0['entropy'],sm.state(ts)[2]])
        count_unit=points[0,7]+1.
        entropy_unit=np.exp(3*x[0])*scale/float(model.entropy(0.,[.9,0.,np.log(.9)]))
        entropy_unit[0]=0.
        q, w, B=local_integral_nodes(7 if refine else 4)

        def rate(xx, u, sv):
            ratio=np.exp(-3*(xx-x[0]))
            if max(abs(u-ONE))==0.:
                T,e,b=sv
            else:
                n,s,ss=ratio*u*scale
                T=brentq(lambda v:sm.state(v)[2]/ss-1.,
                         model.lo,model.hi,xtol=4e-15)
                def inversion(k):
                    d=model.bath(k)
                    return np.array([d['n']/n-1.,d['entropy']/s-1.])
                sol=root(inversion,sv[1:],tol=2e-12)
                if max(abs(inversion(sol.x)))>4e-12:
                    raise ArithmeticError('Independent local dark count/entropy inverse')
                e,b=sol.x
            D=np.exp(b)
            dark=model.bath([e,b])
            H=hubble(sm.state(T)[0],dark['rho'])
            j,S=model.collision(T,D,e)
            n_dot=-j[0]
            sd_dot=-j[1]/D+e*j[0]
            sv_dot=j[1]/T
            if abs(sd_dot+sv_dot-S)>2e-10*max(abs(sd_dot),abs(sv_dot),abs(S),1e-300):
                raise ArithmeticError('First law and separate entropy source closure')
            return np.array([n_dot,sd_dot,sv_dot])/(ratio*H*scale)

        u1=np.zeros(3)
        u2=np.zeros((2,3))
        endpoints=[]
        for left,right in zip(x[:-1],x[1:],strict=True):
            half=(right-left)/2
            nodes=(left+right)/2+half*q
            sv=[model.drift_chart(begin,xx-x[0]) for xx in nodes]
            ys=np.stack([rate(xx,ONE,s) for xx,s in zip(nodes,sv,strict=True)])
            at=u1+half*(B@ys)
            for j,h in enumerate((.002,.001)):
                dc=np.stack([(rate(xx,ONE+h*d,s)-rate(xx,ONE-h*d,s))/(2*h)
                             for xx,d,s in zip(nodes,at,sv,strict=True)])
                u2[j]+=half*(w@dc)
            u1+=half*(w@ys)
            endpoints.append(dict(x=float(right),first=u1.tolist(),second=u2[-1].tolist()))
        projected=lambda v: np.array([count_unit*v[0],entropy_unit@v])
        o1=projected(u1)
        o2=projected(u2[-1])
        weak=np.array(a['passive_replay_tail_total'])[[0,2]]
        live=np.array([a['live_tail_count'],a['live_tail_entropy']])
        dc=np.max(abs(projected(u2[0])-o2))
        if max(abs(o1-weak))>2e-7 or dc>1e-8:
            raise ArithmeticError(('Passive reference or directional differentiation failed',o1-weak,dc))
        err1=abs(o1-live)
        err2=abs(o1+o2-live)
        if np.any(err2>=.3*err1):
            raise ArithmeticError(('Second-order feedback did not substantially improve both observables',err1,err2))
        outputs.append(dict(refined=refine,first=o1.tolist(),second=o2.tolist(),full=live.tolist(),
                            passive=weak.tolist(),first_error=err1.tolist(),second_error=err2.tolist(),
                            step_difference=float(dc),endpoints=endpoints))
    err=max(abs(np.array(outputs[1]['second'])-outputs[0]['second']))
    if err>2e-7 or err>.02*min(abs(np.array(outputs[1]['second']))):
        raise ArithmeticError(('Panel and physics refinement failed',err))
    return dict(scope='A formal multiplier on both collision channels from an exact local restart, not a mediator coupling variation.',
                reference_sha256=PIN,eos_sha256=EOS,observable_fields=['count','entropy'],
                chart=['dark_count','dark_entropy','visible_entropy'],comparison_defect=float(err),rules=outputs)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('eos',type=Path)
    a.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(a.parse_args())),indent=2,allow_nan=False))
