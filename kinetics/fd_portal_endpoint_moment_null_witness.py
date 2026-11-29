"""Construct two smooth shape variations invisible to four endpoint moments."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_endpoint_information_projection import relative_entropy


BANDS=((.7,1.5),(1.8,3.),(3.4,4.8),(5.5,8.5),(16.,38.))


def bump(q,a,b):
    u=np.clip((q-a)/(b-a),0.,1.)
    return 16*(u*(1-u))**2


def perturbation(q, v, f, A, bands=BANDS, amplitude=.05):
    if not 0<amplitude<1.:
        raise ValueError("Need a subunit relative variation")
    if (q.ndim!=1 or len(q)<2 or v.shape!=q.shape or f.shape!=q.shape
            or A.shape!=(4,len(q)) or not all(np.isfinite(x).all() for x in (q,v,f,A))
            or q[0]<0. or np.any(np.diff(q)<=0.) or np.any(v<=0.)
            or np.any((f<=0.)|(f>=1.))):
        raise ValueError("Require finite ordered pivots, positive volumes and interior occupations")
    Q=np.array([f*bump(q,a,b) for a,b in bands])
    L=A@(Q*v).T
    col=np.max(abs(L),axis=0)
    if np.any(col<=0.):
        raise ArithmeticError("A witness band is unresolved")
    M=L/col
    d=np.r_[np.linalg.solve(M[:,:-1],-M[:,-1]),1.]/col
    d*=amplitude/np.max(abs(d))
    delta=d@Q
    error=np.max(abs((A*v)@delta)/((abs(A)*v)@abs(delta)))
    if not error<2e-12 or np.max(abs(delta/f))>amplitude*(1.+2e-13):
        raise ArithmeticError("Null cancellation or relative amplitude failed")
    W=[f-delta,f+delta]
    target=A@(v*f)
    tol=max(np.max(abs((A@(v*p)-target)/target)) for p in W)
    if not tol<3e-15 or any(np.any((p<=0.)|(p>=1.)) or np.any(np.diff(p)>=0.) for p in W):
        raise ArithmeticError("Stored witness is not interior, monotone and moment matched")
    return delta,dict(coefficients=d.tolist(), maximum_relative_nodal_perturbation=float(np.max(abs(delta/f))),
                      maximum_total_relative_residual=float(tol),
                      maximum_scaled_null_residual=float(error),
                      scaled_compensation_matrix_condition=float(np.linalg.cond(M[:,:-1])))


def run(path, radial):
    raw=path.read_bytes()
    x=json.loads(gzip.decompress(raw))
    e=x["endpoint_profile"]
    if x["radial"]!=radial or x["q_max"]!=64. or x["multipliers"]!=[1.] or x["channels"]!="both":
        raise ValueError("Require canonical native charts")
    if (x.get("stop_visible_chart_temperature")!=.0098
            or len(e["trajectories"])!=1):
        raise ValueError("Require 9.8 MeV collision endpoint and one live trajectory")
    m,D0,terminal,observable=(e[k] for k in ("fermion_mass","dark_chart_D0",
                                            "terminal_expansion","observable_expansion"))
    if (not np.isfinite([m,D0,terminal,observable]).all() or m<=0. or D0<=0.
            or terminal<=observable):
        raise ValueError("Require positive scales and terminal expansion after observable expansion")
    q,v,free,fi,li=(np.asarray(a,dtype=float) for a in (
        e["comoving_pivots"],e["control_volume"],e["reference_grid_occupation"],
        e["frozen_trajectory"]["cell_number_increment"],
        e["trajectories"][0]["cell_number_increment"]))
    if (any(a.shape!=(radial+1,) or not np.isfinite(a).all() for a in (q,v,free,fi,li))
            or q[0]!=0. or q[-1]!=x["q_max"] or np.any(np.diff(q)<=0.) or np.any(v<=0.)):
        raise ValueError("Require canonical ordered radial grid and positive control volumes")
    frozen=free+fi/v
    live=free+li/v
    if any(not np.isfinite(a).all() or np.any((a<=0.)|(a>=1.)) for a in (free,frozen,live)):
        raise ValueError("Require finite interior reference, frozen and live occupations")
    p=D0*q*np.exp(-terminal)
    E=np.hypot(m,p)
    K=p*p/(E+m)
    A=np.array([np.ones_like(p),K,p*p/E,p*p/E**2])
    o=D0*q*np.exp(-observable)
    warm=o*o/(np.hypot(m,o)+m)*expit(np.log(np.maximum(q,1.e-200)/32.)/.18)
    delta,row=perturbation(q,v,live,A)
    absolute=v@(warm*delta)
    incr=v@(warm*(live-free))
    fd=v@(warm*(live-frozen))
    full=v@(warm*live)
    if not np.isfinite([absolute,incr,fd,full]).all() or incr==0. or fd==0. or full<=0.:
        raise ArithmeticError("Warm ratio denominators must be finite and nonzero")
    return dict(radial=radial, input_sha256=sha256(raw).hexdigest(), bands=BANDS, **row,
                warm_half_spread=float(absolute), warm_half_spread_over_live_increment=float(absolute/incr),
                warm_half_spread_over_abs_live_minus_frozen=float(absolute/abs(fd)),
                warm_half_spread_over_absolute_warm=float(absolute/full),
                maximum_relative_entropy_per_particle=float(max(v@relative_entropy(live+s*delta,live)
                                    for s in (-1,1))/(v@live)))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("profiles",nargs=2,type=Path)
    a=p.parse_args()
    print(json.dumps(dict(scope=__doc__,rows=[run(x,n) for x,n in zip(a.profiles,(512,1024),strict=True)]),
                     indent=2,allow_nan=False))
