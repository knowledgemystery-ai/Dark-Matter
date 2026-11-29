"""Moment-preserving box-constrained shape stress, not physical evolution."""
import argparse,gzip,json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.special import expit


def run(file):
    b=file.read_bytes()
    a=json.loads(gzip.decompress(b) if file.suffix=='.gz' else b)
    r=a['endpoint_profile']
    D=r['dark_chart_D0']; m=r['fermion_mass']
    q=np.asarray(r['comoving_pivots'])
    vol=np.asarray(r['control_volume'])
    phys=D*np.exp(-r['terminal_expansion'])
    obs=D*np.exp(-r['observable_expansion'])
    E=np.hypot(m,phys*q)
    K=(obs*q)**2/(np.hypot(m,obs*q)+m)
    P=(phys*q)**2/(3*E)
    warm=K*expit(np.log(np.maximum(q,1e-200)/32.)/.18)
    dn=np.asarray(r['trajectories'][0]['cell_number_increment'])
    populated=np.asarray(r['reference_grid_occupation'])*vol+dn
    if np.any((populated<0)|(populated>vol)):
        raise ValueError("Archived shape lies outside cell volume")
    B=np.sum(abs(dn))
    f=np.asarray(r['frozen_trajectory']['reference_observables'])
    v=np.asarray(r['trajectories'][0]['reference_observables'])
    out=[]
    for fraction in (.001,.01):
        budget=B*fraction
        for pressure in (False,True):
            A=np.vstack((np.ones(len(q)),E/E[-1],P/P[-1])) if pressure else np.vstack((np.ones(len(q)),E/E[-1]))
            Aeq=np.hstack((A,-A))
            ceiling=np.r_[(vol-populated)/budget,populated/budget]
            cost=np.r_[warm,-warm]/warm[-1]
            for sign in (1,-1):
                prim=linprog(sign*cost,A_eq=Aeq,b_eq=np.zeros(len(A)),A_ub=np.ones((1,len(cost))),
                    b_ub=[1.],bounds=np.column_stack((np.zeros(len(cost)),np.minimum(ceiling,1.))),method='highs',
                    options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
                if not prim.success:
                    raise ArithmeticError(prim.message)
                dual=prim.ineqlin.marginals[0]+prim.upper.marginals@np.minimum(ceiling,1.)
                residual=sign*cost-Aeq.T@prim.eqlin.marginals-prim.ineqlin.marginals[0]-prim.upper.marginals
                if residual.min()<-3e-9 or np.max(prim.upper.marginals)>3e-9 or prim.ineqlin.marginals[0]>3e-9:
                    raise ArithmeticError('LP dual is not feasible to declared numerical accuracy')
                gap=float(abs(prim.fun-dual))
                if gap>3e-9:
                    raise ArithmeticError('LP primal-dual gap')
                ep=(prim.x[:len(q)]-prim.x[len(q):])*budget
                e=np.clip(ep,-populated,vol-populated)
                clip_size=float(np.sum(abs(e-ep))/budget)
                if clip_size>1e-9:
                    raise ArithmeticError('Too much correction needed for positive witness')
                err=abs(A@e).max()/budget
                if err>1e-8 or np.sum(abs(e))/budget>1+1e-8:
                    raise ArithmeticError("Numerical solution does not close")
                if np.any(e<-populated-1e-10*budget) or np.any(e>(vol-populated)+1e-10*budget):
                    raise ArithmeticError("Physical shell bounding failed")
                out.append(dict(pressure_held=pressure,variation_fraction_of_retained_collision=fraction,
                    bound='min' if sign==1 else 'max',absolute_warm_change=float(e@warm),
                    relative_to_absolute_event_warm_feedback=float((e@warm)/abs(v[-1]-f[-1])),
                    moment_defect_over_variation_budget=float(err),witness_projection_over_budget=clip_size,
                    dimensionless_primal_dual_gap=gap,budget_over_total_retained_number=float(budget/populated.sum()),
                    relative_to_event_warm_increment=float((e@warm)/v[-1]),
                    sparse_witness_normalized_by_variation_budget=[[int(i),float(e[i]/budget)] for i in np.flatnonzero(e)]))
    return dict(radial=a['radial'],feedback_abs=float(abs(v[-1]-f[-1])),results=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('file',type=Path)
    print(json.dumps(run(p.parse_args().file),indent=2,allow_nan=False))
