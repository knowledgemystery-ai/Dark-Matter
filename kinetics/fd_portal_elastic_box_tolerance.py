"""Keep bulk moments exact while bounding the whole discrete heat trace."""
import argparse,gzip,json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog


def run(receipt):
    v=receipt.read_bytes()
    a=json.loads(gzip.decompress(v) if receipt.suffix=='.gz' else v)
    M=np.asarray(a['per_bin'])
    heat=np.asarray(a['local_normalized_heat'])
    W=M[:,5]
    cost=-W/np.max(abs(W))
    bulk=M[:,:3].T
    bulk/=np.max(abs(bulk),axis=1)[:,None]
    _,_,vt=np.linalg.svd(bulk,full_matrices=False)
    E=vt[:3]
    state=np.r_[heat,-heat]
    output=[]
    for tolerance in (1e-8,1e-7,1e-6,1e-5,1e-4):
        # x is the normalized multiplier with 0.01*x physically applied.
        rhs=np.full(len(state),(tolerance-1e-10)/.01)
        q=linprog(cost,A_eq=E,b_eq=np.zeros(3),A_ub=state,b_ub=rhs,bounds=[(-1.,1.)]*len(M),method='highs',
                  options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not q.success:
            raise ArithmeticError("Heat tolerance optimization failed")
        y=q.x
        dual=q.upper.marginals.sum()-q.lower.marginals.sum()+rhs@q.ineqlin.marginals
        r=cost-E.T@q.eqlin.marginals-state.T@q.ineqlin.marginals-q.upper.marginals-q.lower.marginals
        local=.01*(heat@y)
        if abs(q.fun-dual)>2e-8 or np.max(abs(local))>tolerance or np.max(abs(bulk@y))>1e-8:
            raise ArithmeticError((tolerance,abs(q.fun-dual),np.max(abs(r)),np.max(abs(local))))
        if np.max(q.ineqlin.marginals)>1e-8 or np.max(q.upper.marginals)>1e-8 or np.min(q.lower.marginals)<-1e-8:
            raise ArithmeticError("Incorrect dual sign")
        # For every |y_i|<=1, the entire L1 residual bounds the dual error.
        safe_gap=abs(q.fun-dual)+np.sum(abs(r))
        if safe_gap>1e-3:
            raise ArithmeticError("Loose dual enclosure")
        output.append(dict(heat_tolerance=tolerance,observed_heat_fraction_max=float(np.max(abs(local))),
            warm_fraction=.01*float(y@W/W.sum()),scaled_primal_dual_gap=float(abs(q.fun-dual)),
            scaled_dual_residual_enclosure=float(safe_gap),witness=y.tolist()))
    return dict(samples=len(heat),results=output)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    print(json.dumps(run(p.parse_args().receipt),indent=2,allow_nan=False))
