"""The omitted frozen scalar source on the same live hard snapshots; no tail evolution."""
import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from early_pole_archived_shared_cold_window_reference import Cold
from early_pole_decay_mode_clock_reference import G, KAPPA
from early_pole_native_aperture_witness_reference import GRID, occup


def directed_decay_weights(a, b, fs):
    """Represented FD/BE gain, loss, signed net, and affinity (logit convention)."""
    if not np.isfinite(fs) or fs < 0. or not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)):
        raise ValueError("Finite fermion logits and a finite nonnegative scalar occupation are required.")
    # Evaluate the directed weights without forming 1-expit(logit).  In
    # particular a representable vacancy can remain after expit rounds to one.
    log_gain=-np.logaddexp(0.,-a)-np.logaddexp(0.,b)+np.log1p(fs)
    with np.errstate(under='ignore'):
        gain=np.exp(log_gain)
    if fs==0.:
        return gain,np.zeros_like(gain),gain,None
    log_loss=-np.logaddexp(0.,-b)-np.logaddexp(0.,a)+np.log(fs)
    # log((1+fs)/fs), without overflowing the reciprocal of a tiny fs
    # or rounding the ratio to one when fs is very large.
    bose_affinity=(np.log1p(fs)-np.log(fs)) if fs<=1. else np.log1p(1./fs)
    affinity=(a-b)+bose_affinity
    if not np.all(np.isfinite(affinity)):
        raise ArithmeticError("Nonfinite represented decay affinity.")
    # gain/loss = exp(affinity).  Use the larger directed weight and
    # expm1; neither a large nearly equal subtraction nor a growing exp.
    with np.errstate(divide='ignore',under='ignore'):
        loss=np.exp(log_loss)
        log_net=np.where(affinity>=0.,log_gain,log_loss)+np.log(-np.expm1(-abs(affinity)))
        net=np.sign(affinity)*np.exp(log_net)
    if not np.all(np.isfinite(gain)) or not np.all(np.isfinite(loss)) or not np.all(np.isfinite(net)):
        raise ArithmeticError("Nonfinite represented directed decay weight.")
    return gain,loss,net,affinity


def band_kernel(C, E, F, q, ms, fs, radial_order=8, angles=16, ledger=False, *, scale_log=0.):
    P,D = C.M.r[1:]
    ep,ed = E[P],E[D]
    a0,a1=ep.T
    b0,b1=ed.T
    assert min(a1)>0 and min(b1)>0
    es = np.hypot(q,ms)
    left = np.maximum((a0-a1)[:,None], (b0-b1)[None,:]+es)
    right = np.minimum((a0+a1)[:,None], (b0+b1)[None,:]+es)
    iis,jjs = np.where(left<right)
    z,w=roots_legendre(radial_order)
    output=np.zeros(4)
    derivative=np.zeros_like(E) if ledger else None
    signed_terms=[[],[]]
    derivative_terms={} if ledger else None
    entropy=0.
    if not np.isfinite(fs) or fs<0.:
        raise ValueError("Scalar occupation must be finite and nonnegative.")
    if ledger and fs<=0.:
        raise ValueError("A differentiable entropy check requires positive scalar occupation.")
    for i,j in zip(iis,jjs,strict=True):
        ia,ib=P.start+i,D.start+j
        A,B=C.M.cells[ia],C.M.cells[ib]
        def ea(p):return a0[i]+a1[i]*A.basis(p)
        def pb(p):return B.pfrombare(B.ec+B.de*(ea(p)-es-b0[j])/b1[j])
        p0,p1=A.pfrombare(A.ec+A.de*(np.array([left[i,j],right[i,j]])-a0[i])/a1[i])
        v=np.linspace(p0,p1,angles+1)
        knots=[p0,p1]
        for cond in (lambda p:pb(p)-p-q,lambda p:pb(p)-p+q,lambda p:pb(p)+p-q):
            y=cond(v)
            knots.extend(v[y==0].tolist())
            for n in np.flatnonzero(y[:-1]*y[1:]<0):
                knots.append(brentq(cond,v[n],v[n+1],xtol=5e-14))
        s=np.unique(knots)
        lo,hi=s[:-1],s[1:]
        pm=(lo+hi)/2
        km=pb(pm)
        take=(abs(km-pm)<=q)&(q<=km+pm)
        if not np.any(take):continue
        h=(hi[take]-lo[take])[:,None]/2
        pp=(pm[take,None]+h*z).ravel()
        dd=pb(pp)
        assert np.all(abs(dd-pp)<=q+2e-12) and np.all(dd+pp>=q-2e-12)
        E0=ea(pp)
        vD=(b1[j]/B.de)*dd/np.hypot(dd,B.m)
        wq=(h*w).ravel()*pp*dd/(E0*(E0-es)*vD)
        ua,ub=A.basis(pp),B.basis(dd)
        a,b=F[ia,0]+F[ia,1]*ua,F[ib,0]+F[ib,1]*ub
        gain,loss,net,affinity=directed_decay_weights(a,b,fs)
        output[:2]+=np.array([gain,loss])@wq
        n=net*wq
        # Keep individual represented signed products until the final reduction.
        # Rounding a radial subtotal first can erase a residual between cells.
        signed_terms[0].append(n)
        signed_terms[1].append((net*es)*wq)
        if ledger:
            for k,sign,u in ((ia,-1.,ua),(ib,1.,ub)):
                terms=derivative_terms.setdefault(k,[[],[]])
                terms[0].append(sign*n)
                terms[1].append(sign*(n*u))
            entropy+=n@affinity
    output[2:]=[math.fsum(v for part in terms for v in part) for terms in signed_terms]
    if ledger:
        for k,terms in derivative_terms.items():
            derivative[k]=[math.fsum(v for part in t for v in part) for t in terms]
    x=.05 if scale_log==0. else .05*np.exp(scale_log)
    scale=G*KAPPA*x*((1.06*x)**2-ms*ms)/(q*es)
    if ledger:
        return output*scale,derivative*scale,entropy*scale
    return output*scale


def run(path, projection, q_order, radial_order, snapshots):
    with gzip.open(path,'rt') as f:raw=json.load(f)['branches'][projection]
    grid=raw['grid']
    with gzip.open(GRID/f'early-pole-spectrum-{grid}-m06-2026-11-26.json.gz','rt') as f:a=json.load(f)
    C=Cold(grid,1,0,len(raw['snapshots'][0]['cold_bins']),True,exposure=raw['duration'],
           reference_aperture_grid=raw['aperture_grid'],archive_projection=projection)
    assert len(C.M.edge_sets)==len(raw['hard_edge_sets'])
    for x,y in zip(C.M.edge_sets,raw['hard_edge_sets'],strict=True):
        np.testing.assert_array_equal(x,y)
    qref=np.asarray(a['scalar_momentum_edges'])
    counts=np.maximum(0.,np.asarray(a['endpoint_scalar_signed_shell_number_over_T3']))
    fref=counts/(np.diff(qref**3)/(6*np.pi**2))
    cold=np.geomspace(1e-6,1e-5,C.n+1)
    bounds=[1e-8,1e-6,1e-5,.001,.1,5.]
    z,w=roots_legendre(q_order)
    cases=[]
    choices={'first':raw['snapshots'][0],'last':raw['snapshots'][-1]}
    selected = ([(f"step{r['step']}",r) for r in raw['snapshots']] if 'all' in snapshots
                else [(k,choices[k]) for k in snapshots])
    for key,s in selected:
        Y=np.asarray(s['hard_moments'])
        N=np.asarray(s['cold_bins'])
        _,_,_,fs,ms=C.scalar(N)
        E,F,*_=C.M.weights(Y,True)
        central=np.array([band_kernel(C,E,F,q,ms,f,radial_order)[2]
                          for q,f in zip(C.q,fs,strict=True)])*C.sw
        guard=float(np.max(abs(central-np.array(s['instantaneous_source_by_q']))))
        assert guard<1e-10,guard
        eP=E[C.M.r[1]]
        eD=E[C.M.r[2]]
        assert max(eP[:,0]+eP[:,1])-min(eD[:,0]-eD[:,1])<np.hypot(bounds[-1],ms)
        rows=[]
        for lo,hi in zip(bounds[:-1],bounds[1:],strict=True):
            b=np.unique(np.r_[lo,hi,qref[(lo<qref)&(qref<hi)],cold[(lo<cold)&(cold<hi)]])
            # Use log q so both near-IR and broad bands are comparably sampled.
            a0,b0=np.log(b[:-1]), np.log(b[1:])
            h=(b0-a0)[:,None]/2
            pp=np.exp(((a0+b0)[:,None]/2+h*z).ravel())
            ww=(h*w).ravel()*pp**3/(2*np.pi**2)
            f=np.where((cold[0]<=pp)&(pp<=cold[-1]),occup(pp,cold,fs),occup(pp,qref,fref))
            seq=np.array([band_kernel(C,E,F,q,ms,v,radial_order) for q,v in zip(pp,f,strict=True)])
            result=ww@seq
            rows.append(dict(interval=[lo,hi],quad_size=len(pp),gross_gain=float(result[0]),
                             gross_inverse=float(result[1]),net=float(result[2]),
                             scalar_energy_source=float(result[3])))
        cases.append(dict(snapshot=key,step=s['step'],exposure=s['exposure'],scalar_pole=ms,
                          exact_live_cold_node_rate=float(central.sum()),node_replay_defect=guard,rows=rows))
    return dict(grid=grid,projection=projection,q_order=q_order,radial_order=radial_order,cases=cases,
                scope='Frozen tagged scalar source at live snapshots on the same finite hard-leg support; no exterior evolution.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('bundle')
    p.add_argument('--projection',choices=('steps','cell-conservative'),default='steps')
    p.add_argument('--q-order',type=int,default=5)
    p.add_argument('--radial-order',type=int,default=8)
    p.add_argument('--snapshots',nargs='+',choices=('first','last','all'),default=['first','last'])
    a=p.parse_args()
    if min(a.q_order,a.radial_order)<2:
        p.error('Use quadrature orders of at least two.')
    print(json.dumps(run(a.bundle,a.projection,a.q_order,a.radial_order,a.snapshots),
                     indent=2,allow_nan=False))
