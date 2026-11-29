"""Compare held detailed balance under two positive elastic mesh projections."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_balanced_elastic_incidence import compress_elastic,elastic_rhs,entropy
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi,redistrib
from sm_dark_entropy_exchange_reference import StandardModel


def run(eos,restart,order=22,cut=35.):
    for p,h in ((eos,EOS),(restart,PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError('Require exact pinned input')
    _,T0,eta0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    c=CombinedExpansion(sm,PositivePortal((17,44,32)),168)
    stop=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    out=[]
    for dx in (0.,stop/2,stop):
        T,_,l=c.drift_chart([T0,eta0,l0],dx)
        def qmap(E):
            return np.sqrt(np.maximum((E-mchi)*(E+mchi),0.))*np.exp(dx)/D0
        def obs(q):
            p=D0*q*np.exp(-stop)
            k=p*p/(np.hypot(mchi,p)+mchi)
            return np.stack((k,k*expit(np.log(np.maximum(q,1e-200)/32)/.18)),axis=-1)
        def cold(q):
            return expit(eta0-np.hypot(mchi,D0*q)/D0)
        blocks=[(e,w) for m in leptons for e,w in elastic_rows(T,np.exp(l),m,order,cut)]
        exact=np.zeros(2); max_balance=0.; count_exact=0.
        for E,W in blocks:
            Q=qmap(E); f=cold(Q)
            keep=Q<=64
            raw=W*f[:,:,None]*(1-f[:,None,:])*(keep[:,:,None]&keep[:,None,:])
            exact+=np.einsum('ij,ijk->k',redistrib(raw),obs(Q))
            count_exact+=raw.sum()
            therm=expit(-E/T)
            rev=W*therm[:,:,None]*(1-therm[:,None,:])
            max_balance=max(max_balance,np.sum(abs(rev-rev.swapaxes(-1,-2)))/max(rev.sum(),1e-300))
        table=[]
        for n in (64,128,256,512):
            q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),n+1))
            E=np.hypot(mchi,D0*q*np.exp(-dx))
            f=cold(q)
            obs_grid=obs(q)
            pair=[]
            for balance in (False,True):
                G=np.zeros((n+1,n+1))
                for en,W in blocks:
                    G+=compress_elastic(en,W,E,T,balance)
                S=elastic_rhs(G,f)
                y=S@obs_grid
                equilibrium=[]
                for eta in (-1.,0.,1.):
                    fe=expit(eta-E/T)
                    a=fe*(G@(1-fe))
                    equilibrium.append(float(np.sum(abs(elastic_rhs(G,fe)))/a.sum()))
                d0,s0,min0,act=entropy(G,f,E,T)
                fe=expit(-E/T)
                # Choose one small positive occupation tilt along the naive
                # residual, then evaluate the same tilt on both operators.
                if not balance:
                    direction=elastic_rhs(G,fe)
                    adv=expit(-E/T+1e-5*direction/max(abs(direction)))
                d1,s1,min1,act1=entropy(G,adv,E,T)
                if max(abs(d0-s0)/act,abs(d1-s1)/act1)>2e-13:
                    raise ArithmeticError('Independent elastic affinity ledger')
                if balance and (min(min0/act,min1/act1)<-2e-13 or min(s0,s1)<0.):
                    raise ArithmeticError('Balanced matrix produced negative event entropy')
                if not balance and s1>=0.:
                    raise ArithmeticError('Naive near-equilibrium witness failed')
                pair.append(dict(equilibrium_l1_over_gross=equilibrium,rate_bias=(y/exact-1).tolist(),
                                 cold_count_defect_over_gross=float(abs(S.sum())/count_exact),
                                 entropy_for_cold_occupation_per_activity=s0/act,
                                 entropy_for_small_tilt_per_activity=s1/act1))
            table.append(dict(n=n,naive=pair[0],balanced=pair[1]))
        out.append(dict(T=T,within_event_absolute_equilibrium_closure=max_balance,
                        direct_kinetic_and_warm=exact.tolist(),grid=table))
    return dict(scope='Held elastic incidence balance at fixed visible T, no evolution.',
                normalised_eos_sha256=EOS,restart_sha256=PIN,order=order,cut=cut,rows=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--order',type=int,default=22)
    p.add_argument('--cut',type=float,default=35.)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
