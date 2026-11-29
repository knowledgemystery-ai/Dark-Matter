"""Test pressure and speed as independent constraints on the retained FD tail."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import root
from scipy.special import expit, logit

from fd_portal_endpoint_information_projection import entropy, fit, relative_entropy


FAMILIES = dict(N_K=(0,1), N_K_pressure=(0,1,2), N_K_speed=(0,1,3),
                N_K_pressure_speed=(0,1,2,3))


def constrained_fit(v, f, A, anchor):
    """Use the anchor's Fermi metric to orthogonalize physical forces."""
    A=np.asarray(A)
    v=np.asarray(v)
    anchor=np.asarray(anchor)
    w=v*anchor*(1.-anchor)
    _,R=np.linalg.qr(np.sqrt(w[:,None])*A.T,mode="reduced")
    basis=solve_triangular(R.T,A,lower=True)
    norm=np.linalg.norm((basis*w)@basis.T-np.eye(A.shape[0]),ord=np.inf)
    if not norm<2e-10:
        raise ArithmeticError("Ill-conditioned physical force basis")
    l0=logit(anchor)
    target=A@(v*f)
    def state(z):
        return expit(l0+z@basis)
    def func(z):
        return basis@(v*(state(z)-f))
    def jac(z):
        p=state(z)
        return (basis*(v*p*(1.-p)))@basis.T
    sol=root(func,np.zeros(A.shape[0]),jac=jac,tol=2e-12)
    g=state(sol.x)
    residual=float(np.max(abs((A@(v*g)-target)/target)))
    if residual>2e-13 or np.any((g<=0.)|(g>=1.)):
        raise ArithmeticError("Thermal moment fit is not feasible")
    kl=float(v@relative_entropy(f,g))
    deficit=float(v@(entropy(g)-entropy(f)))
    if not (kl>=0 and abs(kl-deficit)<3e-12*float(v@entropy(f))):
        raise ArithmeticError("Entropy closure failed")
    return g,dict(condition_raw_force_matrix=float(np.linalg.cond(R)),
                  orthonormality_residual=float(norm), maximum_relative_moment_residual=residual,
                  relative_entropy_per_particle=kl/target[0], entropy_gap=deficit,
                  monotone_on_retained_grid=bool(np.all(np.diff(g)<0.)))


def run(path, radial):
    raw=path.read_bytes()
    d=json.loads(gzip.decompress(raw))
    e=d["endpoint_profile"]
    if d["radial"]!=radial or d["multipliers"]!=[1.] or d["q_max"]!=64. or d["channels"]!="both":
        raise ValueError("Require retained canonical case")
    q=np.asarray(e["comoving_pivots"])
    v=np.asarray(e["control_volume"])
    f0=np.asarray(e["reference_grid_occupation"])
    fs=[f0]+[f0+np.asarray(x["cell_number_increment"])/v
              for x in (e["frozen_trajectory"],*e["trajectories"])]
    m=e["fermion_mass"]
    p=e["dark_chart_D0"]*q*np.exp(-e["terminal_expansion"])
    E=np.hypot(m,p)
    k=p*p/(E+m)
    p0=e["dark_chart_D0"]*q*np.exp(-e["observable_expansion"])
    warm=p0*p0/(np.hypot(m,p0)+m)*expit(np.log(np.maximum(q,1e-200)/32)/.18)
    A=np.array([np.ones_like(k),k,p*p/E,p*p/E**2])
    basefits=[fit(v,k,s) for s in fs]
    actual=np.array([v@(warm*(s-fs[0])) for s in fs])
    rows={}
    for label,idx in FAMILIES.items():
        fitted=[constrained_fit(v,s,A[list(idx)],g) for s,(g,_) in zip(fs,basefits,strict=True)]
        inc=np.array([v@(warm*(g-fitted[0][0])) for g,_ in fitted])
        rows[label]=dict(states=[meta for _,meta in fitted], fits_warm_increment=inc.tolist(),
                         live_over_actual=inc[-1]/actual[-1],
                         feedback_over_actual=(inc[-1]-inc[1])/(actual[-1]-actual[1]))
    return dict(radial=radial,input_sha256=sha256(raw).hexdigest(),
                state_order=["free","frozen","live"],actual_warm_increment=actual.tolist(),rows=rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("profiles",nargs=2,type=Path)
    a=p.parse_args()
    print(json.dumps(dict(scope=__doc__,rows=[run(x,n) for x,n in zip(a.profiles,(512,1024),strict=True)]),
                     indent=2,allow_nan=False))
