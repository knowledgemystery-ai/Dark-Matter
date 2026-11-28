"""Independent fixed-bath entropy identity on strictly interior quantum states."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from one_to_two_partial_burst_receipt import load_case
from one_to_two_entropy_event_trial import model, pair_logits

FLOOR=2e-13


def run_state(k,y):
    n=k.nq
    p=y[:n];c=y[n:]
    if not np.min(p)>0 or not 0<np.min(c)<=np.max(c)<1:
        raise ValueError('This entropy derivative identity is for strictly interior states')
    lp=-np.log1p(1/p)
    lc=np.log(c)-np.log1p(-c)
    q=k.avg_q
    grad=np.r_[k.phi_volume*(q+lp),k.chi_volume*(q+lc)]
    rhs=k.rhs(0,y,True)
    state=float(np.dot(grad,rhs))
    pp,_=pair_logits(p,k.ip,k.wp,True)
    cc,blocked=pair_logits(c,k.ic,k.wc,False)
    r,g,_=k.event(y)
    elog=(k.parentE+(1-k.wp)*lp[k.ip]+k.wp*lp[k.ip+1]+
          (1-k.wc)*lc[k.ic]+k.wc*lc[k.ic+1])
    a=k.parent_fermi
    F=a*(1-cc)*(1+pp)
    B=(1-a)*cc*pp
    direct=np.log(F)-np.log(B)
    by_shell=float(np.dot(r,elog))
    by_flux=float(-np.dot(r,direct))
    gross=max(float(np.dot(g,1+abs(elog))),1e-100)
    per_event=r*direct
    if (np.any(blocked) or min(per_event)<-2e-14*gross or
        abs(state-by_shell)>2e-13*gross or abs(by_shell-by_flux)>2e-13*gross or state>2e-13*gross):
        raise ArithmeticError('Exact independent paired entropy-dissipation ledger failed')
    return dict(shell_gradient_rate=state,interpolated_affinity_rate=by_shell,original_forward_reverse_rate=by_flux,
                gross_scale=gross,relative_gross_reclosure=max(abs(state-by_shell),abs(by_shell-by_flux))/gross)


def run(root):
    out=[]
    for g in range(3):
        k=model(g)
        n=k.nq
        seeds=[]
        t=np.r_[1/np.expm1(k.avg_q),expit(-k.avg_q)]
        seeds.append(('exact-common-temperature',t))
        rng=np.random.default_rng(439+g)
        for i in range(4):
            seeds.append((f'interior-{i}',np.r_[np.exp(rng.uniform(-8,4,n)),rng.uniform(.002,.998,n)]))
        for j in (0,3,4):
            _,r,d=load_case(root,g,j,False,True)
            v=r['cases'][0]
            p=np.maximum(v['terminal_bose_occupation'],FLOOR)
            c=np.clip(v['terminal_daughter_occupation'],FLOOR,1-FLOOR)
            seeds.append((f'archived-floor-seed{j}-{d}',np.r_[p,c]))
        for name,y in seeds:
            u=run_state(k,y)
            if name[0:5]!='exact' and not u['original_forward_reverse_rate']<0:
                raise ArithmeticError('Expected a resolved nonthermal example')
            out.append(dict(grid_index=g,state=name,**u))
    return dict(scope='Interior fixed-bath quantum free-energy dissipation for the separate reconstructed common-event operator. No boundary differentiability or physical prediction.',
                recorded_archive_floor=FLOOR,states=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
