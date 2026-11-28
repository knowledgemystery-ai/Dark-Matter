"""Minimum common exact clock area for one prescribed contraction margin."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import linprog

from fd_portal_entropy_held_cap_envelope import bracket,convert
from fd_portal_entropy_joint_matrix_margin import DATE, MATRIX_SHA, directional,exact_forms,val
from fd_portal_entropy_slew_clock_exact_certificate import slopes,sym

TARGET=F('1e-6')
CAPS=list(map(F,[12,14,16]))
ENVELOPE_SHA='8a2ce3fcd87b816740f7b99ccca9350d330e86f5feb13e573fb91c867bdf2801'


def solve(H,R,width,cap,target):
    H,R=np.asarray(H),np.asarray(R)
    w=list(map(val,width))
    mass=sum(w)
    T=[(a+b)/(2*mass) for a,b in zip(w[:-1],w[1:],strict=True)]
    c=[a/mass for a in w]
    E,M=exact_forms(H,R)
    A,p=slopes(width)
    EF=[sym(a+np.sum(b,axis=0)) for a,b in zip(H,R,strict=True)]
    directions=[]; gg=[]; bb=[]

    def add(i,v):
        directions.append((i,v.copy()))
        gg.append(np.einsum('i,kij,j->k',v,R[i],v))
        bb.append(v @ EF[i] @ v + float(target)*(v@v))

    for i,a in enumerate(EF):
        add(i,eigh(a)[1][:,-1])
    obj=list(map(float,c))
    for _ in range(72):
        X=np.r_[-np.asarray(gg),A]
        y=np.r_[-np.asarray(bb)-2e-11,p*float(cap)*(1-1e-10)]
        z=linprog(obj,A_ub=X,b_ub=y,bounds=(0,1),method='highs',
                  options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        if not z.success:
            raise ArithmeticError('Feasible shared finite margin search did not resolve')
        K=[sym(x-np.tensordot(z.x,r,axes=1))+float(target)*np.eye(2) for x,r in zip(EF,R,strict=True)]
        ev=[eigh(a) for a in K]
        e=max(range(len(ev)),key=lambda i:ev[i][0][-1])
        if ev[e][0][-1]<3e-10:
            break
        add(e,ev[e][1][:,-1])
    else:
        raise ArithmeticError('Directional cutting loop did not close')

    def exact(d):
        if min(d)<0 or max(d)>1 or any(abs(a-b)>cap*s for a,b,s in zip(d[:-1],d[1:],T,strict=True)):
            return None
        dets=[]
        for h,r in zip(E,M,strict=True):
            a,b,c0,d0=(h[i][j]-sum(u*f[i][j] for u,f in zip(d,r,strict=True))+(target if i==j else 0)
                       for i,j in ((0,0),(0,1),(1,0),(1,1)))
            det=a*d0-(b+c0)**2/4
            if max(a,d0)>=0 or det<=0:
                return None
            dets.append(det)
        return dets

    for t in (0.,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5):
        d=list(map(val,np.clip((1-t)*z.x+t,0,1)))
        dets=exact(d)
        if dets is not None:
            high=sum(a*b for a,b in zip(d,w,strict=True))
            break
    else:
        raise ArithmeticError('No exact simultaneous primal found')
    weights=list(map(val,np.maximum(-z.ineqlin.marginals,0)))
    lam=weights[:len(gg)]; mu=weights[len(gg):]
    rhs=-cap*sum(a*b for a,b in zip(mu,T+T,strict=True))
    K0=[F(0)]*len(w)
    v=[]
    for g,(i,x) in zip(lam,directions,strict=True):
        y=list(map(val,x))
        v.append([i,y])
        rhs+=g*(directional(E[i],y)+target*sum(a*a for a in y))
        for j,R0 in enumerate(M[i]):
            K0[j]+=g*directional(R0,y)
    for j,t in enumerate(mu):
        i=j%(len(w)-1)
        s=1 if j<len(w)-1 else -1
        K0[i]+=s*t
        K0[i+1]-=s*t
    low=mass*(rhs+sum(min(ci-ki,0) for ci,ki in zip(c,K0,strict=True)))
    if not 0<low<=high or high-low>F('5e-13'):
        raise ArithmeticError(('Exact minimum-area gap too wide',float(low),float(high)))
    return dict(cap=cap,exact_area_bounds=[low,high],area_display=[nextafter(float(low),-inf),nextafter(float(high),inf)],
                strict_shared_vector=d,determinants=dets,directional_constraints=v,
                directional_multipliers=lam,adjacent_multipliers=mu)


def run(root):
    p=(root/f'fd-portal-entropy-minimum-slew-matrices-{DATE}.json').read_bytes()
    q=(root/f'fd-portal-entropy-held-cap-envelope-{DATE}.json').read_bytes()
    if [sha256(s).hexdigest() for s in (p,q)]!=[MATRIX_SHA,ENVELOPE_SHA]:
        raise ArithmeticError('Use the unchanged exact matrix pair and fixed-area envelope')
    x=json.loads(p)['rows']
    env=json.loads(q)
    W=x[0]['exact_binary_widths']
    if any(t['exact_binary_widths']!=W for t in x):
        raise ArithmeticError('Both numerical forms must use the same held intervals')
    H=[a['normalized_reference_form'] for a in x]
    R=[a['normalized_interval_excess_forms'] for a in x]
    A=F(env['exact_clock_ceiling'])
    rows=[]
    for v in CAPS:
        r=solve(H,R,W,v,TARGET)
        lo,hi=r['exact_area_bounds']
        fall,rise=bracket(env,v)
        if (fall>TARGET and not hi<=A) or (rise<TARGET and not lo>A):
            raise ArithmeticError('Minimum-area proof conflicts with previous fixed-area margin interval')
        r['relative_area_change_vs_previous_ceiling_display']=[float(lo/A-1),float(hi/A-1)]
        rows.append(r)
    if any(b['exact_area_bounds'][1]>=a['exact_area_bounds'][0] for a,b in zip(rows[:-1],rows[1:],strict=True)):
        raise ArithmeticError('The exact tested costs must distinguish each cap')
    return convert(dict(target_margin=TARGET,exact_previous_common_clock_ceiling=A,rows=rows,
                        fixed_area_reference_sha256=ENVELOPE_SHA,matrix_sha256=MATRIX_SHA,
                        scope='Exact same inputs, fixed normalized two-matrix/eight-control optimization only. No arbitrary waveform, time integration, continuum error or physical EOS claim.'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
