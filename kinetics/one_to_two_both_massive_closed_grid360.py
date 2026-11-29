"""Conservative dual-mass receiving events with a dynamically closed mother."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from scipy.special import expit,xlogy

from one_to_two_both_massive_conservative import BothMassive,admit as held_admit
from one_to_two_massive_donor_event_stage import M
from one_to_two_massive_donor_closed import MassiveClosed
from one_to_two_massive_donor_closed_flow import atom
from one_to_two_q_first_live_parent import Closed

CLOCK=.02
STRIDE=2000
PARENT=216


from one_to_two_both_massive_grid_cross import BothMassiveGrid
from one_to_two_both_massive_fixed_events_grid360 import FrozenG360,signature
from one_to_two_both_massive_closed import admit

class Closed360(MassiveClosed):
    def __init__(self,mode):
        k=BothMassiveGrid(.05,360) if mode=='regenerated' else FrozenG360(.05)
        k.M1_T=M
        Closed.__init__(self,k,PARENT)
        self.r=.9
        self.vol_energy=np.r_[k.phi_volume*k.phi_energy,k.chi_volume*k.chi_energy,self.volume*self.en]


def run(mode,steps,path):
    a=Closed360(mode);k=a.k;n=k.nq
    ident=dict(mode=mode,steps=steps,scalar_over_M=.05,receivers=360,event_sha256=signature(k),closed_parent_shells=PARENT,admission=admit(a),
         source_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in map(Path,
            (__file__,a.step.__code__.co_filename,k.__init__.__code__.co_filename,k.event.__code__.co_filename))})
    if ident['admission']['event_chart']!=held_admit(k):
        raise ArithmeticError('Require matched held and closed adapted event chart')
    y0=a.seed();y=y0.copy()
    h=CLOCK/steps
    v=k.phi_volume;w=k.chi_volume
    z0,z1=k.edges[:-1],k.edges[1:]
    sub=np.maximum(np.minimum(.003,z1)**3-z0**3,0)/(z1**3-z0**3)
    def entropy(y):
        x=y[:n];q=np.zeros_like(x)
        np.divide(1.,x,out=q,where=x>1e-300)
        def ferm(f):return -xlogy(f,f)-xlogy(1-f,1-f)
        return float(v@(np.log1p(x)+x*np.log1p(q))+w@ferm(y[n:2*n])+a.volume@ferm(y[2*n:]))
    s0=entropy(y0);last=s0
    def validate(x,G):
        if x.shape!=(2*n+PARENT,) or not np.isfinite(x).all() or x.min()<0 or x[n:].max()>1:
            raise ArithmeticError('Physical admissibility')
        N,D,P,E=a.balances(x-y0)
        if max(abs(N+P),abs(D+P),abs(E))>2e-8*G:
            raise ArithmeticError('Two closed number ledgers and energy')
        return N,D,P,E
    path.mkdir(parents=True,exist_ok=True)
    checkpoints={i:path/f'{mode}-n{steps}-i{i}.json' for i in range(STRIDE,steps+1,STRIDE)}
    b0=0;G=L=0.; rows=[]
    for i,f in checkpoints.items():
        if not f.exists():
            if any(q.exists() for j,q in checkpoints.items() if j>i):
                raise ArithmeticError('Refuse noncontiguous restart')
            break
        c=json.loads(f.read_bytes());y=np.asarray(c['state']);G,L=c['gross_limited'];b0=i;rows=c['clocks']
        if c['identity']!=ident or c['step']!=i or not 0<=L<=G:
            raise ArithmeticError('Checkpoint source, geometry and refinement must match')
        validate(y,G);s=entropy(y)
        if not np.isclose(s,c['entropy'],rtol=0,atol=2e-14) or s<last-2e-13:
            raise ArithmeticError('Restart entropy')
        last=s
    for j in range(b0+1,steps+1):
        u,g,l=a.step(y,h);m,gg,ll=a.step(u,h);y=(y+m)/2
        G+=.5*h*(g+gg);L+=.5*h*(l+ll)
        if j in checkpoints or j in (steps//2,steps):
            N,D,P,E=validate(y,G);s=entropy(y)
            if s<last-2e-13:raise ArithmeticError('Closed three-species entropy sampling')
            last=s
            if j in (steps//2,steps):
                d,r,g=a.derivative(y)
                scalar=v*y[:n];rate=v*d[:n]
                rows.append(dict(tGamma=j*h,scalar_N=N,donor_N=D,mother_deficit_N=-P,
                    energy_absolute_residual=abs(E),entropy_increase=s-s0,
                    cold_N_q003=float(sub@scalar),cold_rate_q003=float(sub@rate),
                    direct_cold_rate_q003=float(np.sum(r[k.qphi<.003])),total_N_rate=float(np.sum(rate)),
                    limiter_fraction=L/G))
            if j in checkpoints:
                d,r,_=a.derivative(y)
                signed=[float(sub@(v*d[:n])),float(np.sum(r[k.qphi<.003]))]
                atom(checkpoints[j],dict(identity=ident,step=j,state=y.tolist(),gross_limited=[G,L],entropy=s,clocks=rows,cut_rates=signed))
    if [c['tGamma'] for c in rows]!=[.01,.02]:
        raise ArithmeticError('Both time outputs required')
    return dict(scope='Separate dual-daughter finite-mass G360 closed mother, fixed dimensionless width; no cosmology.',
                identity=ident,clocks=rows,state=y.tolist())




if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('fixed','regenerated'))
    p.add_argument('steps',type=int,choices=(8000,16000))
    p.add_argument('path',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
