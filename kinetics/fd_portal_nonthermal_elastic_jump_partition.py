"""Attribute the exact warm jump and the Taylor error to directed lanes."""
import argparse,json
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from scipy.special import expit
from fd_portal_nonthermal_elastic_jump import (EOS,PIN,StandardModel,CombinedExpansion,
    free_background,hubble,mchi,PositivePortal,weights,elastic_rows,leptons)


def run(eos,restart,segments=32):
    for path,expected in ((eos,EOS),(restart,PIN)):
        if sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError('Use exact frozen-chart inputs')
    if segments<2 or segments%2:
        raise ValueError('Require an even time panel count')
    _,T0,eta,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    d=np.exp(l0)
    s=StandardModel(eos)
    chart=CombinedExpansion(s,PositivePortal((21,52,40),75.),192)
    end=np.log(s.state(T0)[2]/s.state(.0107)[2])/3
    pref=d*np.exp(-end)
    grid=np.linspace(0,end,segments+1)
    rows=[]
    for x in grid:
        T,_,ell=chart.drift_chart([T0,eta,l0],x)
        D=np.exp(ell)
        H=hubble(s.state(T)[0],free_background(x,d,eta,168,96.)[1])
        out=np.zeros((3,4,4))
        for i,m in enumerate(leptons):
            for E,W in elastic_rows(T,D,m,28,42.):
                q=np.sqrt((E-mchi)*(E+mchi))*np.exp(x)/d
                ff=expit(eta-np.hypot(mchi,d*q)/d)
                take=q<=64.
                J=W*ff[:,:,None]*(1-ff[:,None,:])*(take[:,:,None]&take[:,None,:])
                lane=2*(q[:,:,None]>=32.).astype(int)+(q[:,None,:]>=32.)
                dq=q[:,None,:]-q[:,:,None]
                U,V,C=weights(q,pref)
                y=U[:,None,:,1]-U[:,:,None,1]
                z=V[:,:,None,1]*dq+.5*C[:,:,None,1]*dq**2
                for k,quantity in enumerate((y,abs(y),z,abs(z-y))):
                    out[i,:,k]+=np.bincount(lane.ravel(),weights=(quantity*J).ravel(),minlength=4)
        rows.append(out*np.exp(3*x)/H)
    a=simpson(np.asarray(rows),x=grid,axis=0)
    total=a.sum(axis=(0,1))
    return dict(scope='Classification of directed elastic events only; q=32 lane does not change the smooth warm observable.',
        time_panels=segments,flavors=['electron','muon','tau'],
        lanes=['low-to-low','low-to-high','high-to-low','high-to-high'],
        observables=['exact_signed','exact_absolute','q_taylor_signed','q_taylor_absolute_error'],
        signed_increments=a.tolist(),exact_activity_shares=(a[:,:,1]/total[1]).tolist(),
        signed_error_over_entire_net=((a[:,:,2]-a[:,:,0])/total[0]).tolist(),total=total.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--segments',type=int,default=32)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
