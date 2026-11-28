"""Maximize a shared finite isotropic contraction margin on two held matrices."""
import argparse
from fractions import Fraction as F
import hashlib
import json
from math import inf,nextafter
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import linprog

from fd_portal_entropy_slew_clock_exact_certificate import slopes,sym

CAP=F(16)
DATE='2026-11-28'
MATRIX_SHA='828b154cae96ce58bf9d855be8682d002ffc3cd60606d31a6eb5be76e9912342'
EXCESS_AREA=F(10001,10000)


def val(x):
    return F(float(x))


def exact_forms(H,R):
    E=[[[val(v) for v in row] for row in x] for x in H]
    R=[[[[val(v) for v in row] for row in q] for q in z] for z in R]
    for b,c in zip(E,R,strict=True):
        for i in range(2):
            for j in range(2):
                b[i][j]+=sum(q[i][j] for q in c)
    return E,R


def directional(M,u):
    return sum(M[i][j]*u[i]*u[j] for i in range(2) for j in range(2))


def solve(H,R,width,area,ref,cap=CAP,certificate_sink=None):
    H,R=np.asarray(H),np.asarray(R)
    w=list(map(val,width)); W=sum(w)
    U=[x/W for x in w]
    T=[(a+b)/(2*W) for a,b in zip(w[:-1],w[1:],strict=True)]
    p=T+T; L=len(w)
    A,P=slopes(width)
    E,Q=exact_forms(H,R)
    dlim=area/W

    def exact(d,rho):
        x=list(map(val,d)); r=val(rho)
        if (min(x)<0 or max(x)>1 or not 0<=r<=1 or
            sum(a*b for a,b in zip(x,U,strict=True))>dlim or
            any(abs(a-b)>cap*c for a,b,c in zip(x[:-1],x[1:],T,strict=True))):
            return None
        det=[]
        for h,t in zip(E,Q,strict=True):
            K=[[h[i][j]-sum(v*z[i][j] for v,z in zip(x,t,strict=True))+(r if i==j else 0) for j in range(2)] for i in range(2)]
            off=(K[1][0]+K[0][1])/2
            u=K[0][0]*K[1][1]-off*off
            if K[0][0]>=0 or u<=0:
                return None
            det.append(u)
        return x,det

    if exact(ref,0.) is None:
        raise ArithmeticError('Need the original strict shared low-area witness')
    EF=np.asarray([sym(h+q.sum(axis=0)) for h,q in zip(H,R,strict=True)])
    vectors=[]; g=[]; b=[]; norms=[]
    def add(i,v):
        vectors.append((i,v.copy()))
        g.append(np.einsum('i,kij,j->k',v,R[i],v))
        b.append(v@EF[i]@v)
        norms.append(v@v)

    for i,e in enumerate(EF):
        add(i,eigh(e)[1][:,-1])
    for _ in range(72):
        C=np.r_[np.c_[-np.asarray(g),norms],np.c_[A,np.zeros(len(A))],
                 np.r_[list(map(float,U)),0.][None,:]]
        target=np.r_[-np.asarray(b)-2e-11,P*float(cap)*(1-1e-11),float(dlim)-2e-12]
        ans=linprog(np.r_[np.zeros(L),-1.],A_ub=C,b_ub=target,bounds=[(0,1)]*(L+1),method='highs',
                    options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        if not ans.success:
            raise ArithmeticError('Joint finite-margin candidate search did not resolve')
        d,trial=ans.x[:-1],ans.x[-1]
        matrices=[sym(h-np.tensordot(d,R[i],axes=1)) for i,h in enumerate(EF)]
        eig=[eigh(h) for h in matrices]
        i=max(range(len(eig)),key=lambda z:eig[z][0][-1])
        if eig[i][0][-1]+trial<3e-10:
            break
        add(i,eig[i][1][:,-1])
    else:
        raise ArithmeticError('Joint finite-margin directions exceeded the gate')
    for t in (0.,1e-10,1e-9,1e-8,1e-7,1e-6):
        v=np.clip((1-t)*d+t*np.asarray(ref),0,1)
        r=min(-eigh(sym(e-np.tensordot(v,R[i],axes=1)),eigvals_only=True)[-1] for i,e in enumerate(EF))-3e-12
        ans0=exact(v,r)
        if ans0 is not None:break
    else:
        raise ArithmeticError('No exact joint primal at the frozen clock ceiling')
    x,det=ans0
    dual=list(map(val,np.maximum(-ans.ineqlin.marginals,0.)))
    lam=dual[:len(b)]; mu=dual[len(b):-1]; nu=dual[-1]
    B=-sum(a*b*cap for a,b in zip(mu,p,strict=True))-nu*dlim
    Y=[-nu*v for v in U]; Rnorm=F(0)
    for a,(i,v) in zip(lam,vectors,strict=True):
        q=list(map(val,v))
        B+=a*directional(E[i],q)
        Rnorm+=a*sum(z*z for z in q)
        for j,M in enumerate(Q[i]):
            Y[j]+=a*directional(M,q)
    for j,v in enumerate(mu):
        i=j%(L-1)
        s=1 if j<L-1 else -1
        Y[i]+=v*s
        Y[i+1]-=v*s
    hi=sum(max(y,0) for y in Y)-B+max(1-Rnorm,0)
    lo=val(r)
    if not 0<lo<=hi or hi-lo>F('0.00000005'):
        raise ArithmeticError(('Exact joint proof did not close',float(lo),float(hi)))
    if certificate_sink is not None:
        response=sum(a*b for a,b in zip(mu,p,strict=True))
        certificate_sink(dict(cap=cap,lower=lo,upper=hi,upper_slope=response,anchor=x,
                              normalized_area_ceiling=dlim,dual_directions=[(i,list(map(val,v))) for i,v in vectors],
                              dual_direction_weights=lam,dual_slew_weights=mu,dual_area_weight=nu))
    data=[sym(f-np.tensordot(np.asarray(list(map(float,x))),R[i],axes=1)) for i,f in enumerate(EF)]
    discrepancy=float(max(np.linalg.norm(b-a,ord=2) for a in data for b in data))
    return dict(shared_margin_interval=[nextafter(float(lo),-inf),nextafter(float(hi),inf)],
                both_strict_determinants=[float(z) for z in det],
                observed_form_pair_distance_spectral=discrepancy,
                same_suppression=[float(z) for z in x],view_count=len(H),
                common_area_ceiling=float(area),actual_area=float(sum(a*b for a,b in zip(w,x,strict=True))),
                adjacent_variation_cap=float(cap),necessary_directions=len(b))


def run(root):
    d=root/f'fd-portal-entropy-minimum-slew-matrices-{DATE}.json'
    p=d.read_bytes()
    if hashlib.sha256(p).hexdigest()!=MATRIX_SHA:
        raise ArithmeticError('The previously archived exact binary matrix pair is required')
    M=json.loads(p)
    t=root/f'fd-portal-entropy-slew-limited-exact-clock-budget-{DATE}.json'
    q=json.loads(t.read_bytes())
    if M['edges']!=q['edges'] or M['table_input_sha256']!=q['table_input_sha256']:
        raise ArithmeticError('The earlier strict witness must use the same frozen intervals')
    a=M['rows']
    width=a[0]['exact_binary_widths']
    if any(z['exact_binary_widths']!=width for z in a):
        raise ArithmeticError('Need both exact held meshes at the same widths')
    maxarea=min(val(z['unrestricted_area_interval'][1])*EXCESS_AREA for z in a)
    ref=q['rows'][0]['cases'][-1]
    if ref['normalized_midpoint_slew_cap']!=16.:
        raise ArithmeticError('Expected old strict finite cap witness')
    return dict(**solve([z['normalized_reference_form'] for z in a],
                        [z['normalized_interval_excess_forms'] for z in a],width,maxarea,
                        ref['strict_feasible_suppression']),
                same_matrix_archive_sha256=MATRIX_SHA,
                previous_witness_sha256=hashlib.sha256(t.read_bytes()).hexdigest(),
                scope='Shared finite 2x2 symmetric-form margin for exact held numerical inputs only. No physical EOS, continuum error, or arbitrary waveform conclusion.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
