"""Test whether a count-preserving, sign/capacity-respecting two-moment event remap fits the original stencil."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_partial_burst_control import XIS, daughter_seed, kernel
from one_to_two_partial_burst_receipt import load_case, read, terminal_energy

BASE='38834ca2ac1e126eb895c4eaca38d8e9fb7332e422daf47c26d97301b0632520'
U=np.finfo(float).eps


def reproject(e,r,target):
    if e.shape!=r.shape or e.ndim!=2 or e.shape[1]!=len(target) or np.min(r)<0:
        raise ValueError('Ordered positive gross distributions on same event stencil required')
    g=np.sum(r,axis=0)
    safe=np.where(g>0,g,1.)
    mm=np.sum(r*e,axis=0)/safe
    l=np.min(np.where(r>0,e,np.inf),axis=0)
    h=np.max(np.where(r>0,e,-np.inf),axis=0)
    tol=32*U*np.maximum(abs(target),1e-99)
    on=g>0
    feasible=on & (l-tol<=target) & (target<=h+tol)
    bad=on & ~feasible
    cols=np.flatnonzero(feasible & (abs(mm-target)>tol))
    good=np.copy(r)
    if len(cols):
        hi=(target[cols]>mm[cols])
        le=np.argmin(np.where(r[:,cols]>0,e[:,cols],np.inf),axis=0)
        he=np.argmax(np.where(r[:,cols]>0,e[:,cols],-np.inf),axis=0)
        j=np.where(hi,he,le)
        ext=e[j,cols]
        z=np.clip((target[cols]-mm[cols])/(ext-mm[cols]),0.,1.)
        good[:,cols]*=(1-z)
        good[j,cols]+=z*g[cols]
    if np.min(good)<0 or np.any(good[r==0]!=0):
        raise ArithmeticError('A remap cannot make a forbidden channel positive')
    if np.max(abs(np.sum(good,axis=0)-g)/safe)>5e-15:
        raise ArithmeticError('Gross number per individual event must not change')
    err=abs(np.sum(good*e,axis=0)-g*target)
    if np.any(err[feasible]>1e-14*(g*abs(target))[feasible]):
        raise ArithmeticError('Feasible event not energy matched')
    return good,bad


def channels(k,y,stim):
    vals=[]; en=[]
    phi=y[:k.nq]; chi=y[k.nq:]
    for i in (0,1):
        p=phi[k.ip+i]
        w=k.wp if i else 1-k.wp
        for j in (0,1):
            c=chi[k.ic+j]
            a=k.parent_fermi
            v=k.wc if j else 1-k.wc
            wt=k.rateprefactor*w*v
            vals.append((wt*a*(1-c)*(1+p if stim else 1.),wt*(1-a)*c*p))
            en.append(k.avg_q[k.ip+i]+k.avg_q[k.ic+j])
    A,R=np.transpose(np.asarray(vals),(1,0,2))
    if min(np.min(A),np.min(R))<0:
        raise ArithmeticError('Only directly admissible nonnegative and Pauli-bounded states')
    return np.asarray(en),A,R


def audit(k,y,stim):
    e,A,R=channels(k,y,stim)
    m=k.parentE
    P,na=reproject(e,A,m)
    Q,nr=reproject(e,R,m)
    original_net=A-R
    d0=float(np.sum((e-m)*original_net))
    d1=float(np.sum((e-m)*(P-Q)))
    gross=max(float(np.sum(m*abs(original_net))),1e-100)
    p=[]
    for bad,base in ((na,A),(nr,R)):
        g=np.sum(base,axis=0)
        total=float(np.sum(g))
        p.append(dict(positive_events=int((g>0).sum()),impossible_events=int(bad.sum()),
                      fraction_gross_number_impossible=float(np.sum(g[bad]))/total if total>0 else 0.))
    h=float(np.sum((e-m)*np.where(na[None,:],A,0.))-
            np.sum((e-m)*np.where(nr[None,:],R,0.)))
    if abs(h-d1)>3e-13*gross:
        raise ArithmeticError('Any corrected residual must come only from impossible gross directions')
    return dict(stimulated=stim,forward_inverse=p,old_relative_defect=d0/gross,
                remaining_relative_defect=d1/gross)


def run(root,receipt):
    summary,h=read(receipt)
    if h!=BASE:raise ArithmeticError('Use the exact original seeded negative-control receipt')
    out=[]
    for g in range(3):
        k=kernel(g)
        for j,xi in enumerate(XIS):
            name,a,b=load_case(root,g,j,False,True)
            if summary['complete_raw_case_sha256'][name.removesuffix('.gz')]!=b:
                raise ArithmeticError('Raw state changed')
            for case,s in zip(a['cases'],summary['projections'][j]['terminal_energy_by_grid'][g],strict=True):
                p=np.asarray(case['terminal_bose_occupation'])
                c=np.asarray(case['terminal_daughter_occupation'])
                if min(np.min(p),np.min(c))<-1e-8 or np.max(c)>1+1e-8:
                    raise ArithmeticError('Cannot round off a significant quantum-boundary defect')
                # Discard only tiny negative integrator roundoff to obtain a nonnegative
                # gross control, and compare its uncorrected output to the original.
                y=np.r_[np.maximum(p,0),np.clip(c,0,1)]
                plain=terminal_energy(k,case)
                r=audit(k,y,case['stimulated'])
                if s!=plain or abs(r['old_relative_defect']-s['deposition_defect_relative_to_gross_event_energy'])>1e-10:
                    raise ArithmeticError('Baseline independently realized energy defect did not reproduce')
                start=np.r_[np.zeros(k.nq),daughter_seed(k,xi)]
                out.append(dict(grid_index=g,xi=xi,initial=audit(k,start,case['stimulated']),terminal=r))
    return dict(scope='Feasibility of same-stencil convex correction of separate positive gross directions on saved states. No revised dynamics or equilibrium claim.',
                stock_seeded_summary_sha256=BASE,rows=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('receipt',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
