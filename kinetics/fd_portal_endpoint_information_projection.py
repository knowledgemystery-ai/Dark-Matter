"""Fit the maximum-entropy FD profile on the retained endpoint control volumes."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit, xlogy


def entropy(f):
    return -xlogy(f,f)-xlogy(1.-f,1.-f)


def relative_entropy(f, g):
    # Poisson KL terms cancel the first-order difference exactly. Near
    # equality, evaluate the quadratic one by a short convergent series.
    def positive_term(b,a):
        d=b-a
        close=abs(d)<1e-4*a
        z=d[close]/a[close]
        ans=np.empty_like(d)
        ans[close]=a[close]*z*z*(.5+z*(-1./6+z*(1./12+z*(-1./20+z/30))))
        ans[~close]=xlogy(b[~close],b[~close]/a[~close])-d[~close]
        return ans
    return positive_term(f,g)+positive_term(1.-f,1.-g)


def fit(volume, kinetic, f):
    """Match N and K exactly, with finite positive slope and interior FD bins."""
    if np.any(volume<=0.) or np.any(np.diff(kinetic)<=0.) or np.any((f<=0.)|(f>=1.)):
        raise ValueError("Require positive ordered control volumes and interior occupations")
    target=np.array([volume@f,volume@(f*kinetic)])
    scale=target[1]/target[0]
    y=kinetic/scale
    basis=np.vstack((np.ones_like(y),y))
    target[1]/=scale
    B=basis*volume
    def state(z):
        return expit(z[0]+z[1]*y)
    def fun(z):
        return B@state(z)/target-1.
    def jac(z):
        p=state(z)
        return ((B*(p*(1.-p)))@basis.T)/target[:,None]
    sol=root(fun,[-.7,-1.5],jac=jac,tol=2e-12)
    if np.max(abs(fun(sol.x)))>3e-13 or sol.x[1]>=0. or not np.isfinite(sol.x).all():
        raise ArithmeticError("Positive thermal projection did not recover both moments")
    g=state(sol.x)
    if np.any((g<=0.)|(g>=1.)):
        raise ArithmeticError("Thermal fit left the open Fermi interval")
    d=relative_entropy(f,g)
    divergence=float(volume@d)
    gap=float(volume@(entropy(g)-entropy(f)))
    if divergence<0. or abs(divergence-gap)>1e-12*max(float(volume@entropy(f)),1e-290):
        raise ArithmeticError("Maximum-entropy and relative-entropy ledgers disagree")
    return g,dict(eta=float(sol.x[0]), temperature_GeV=float(-scale/sol.x[1]),
                  number=float(target[0]),kinetic_GeV=float(target[1]*scale),
                  maximum_relative_moment_residual=float(np.max(np.abs(fun(sol.x)))),
                  entropy=float(volume@entropy(f)),fd_relative_entropy=divergence,
                  entropy_gap=gap,relative_entropy_per_particle=divergence/float(target[0]))


def audit(file, radial):
    raw=file.read_bytes()
    d=json.loads(gzip.decompress(raw))
    if d["radial"]!=radial or d["q_max"]!=64. or d["multipliers"]!=[1.] or d["channels"]!="both":
        raise ValueError("Require canonical endpoints")
    e=d["endpoint_profile"]
    if e["terminal_expansion"]<=e["observable_expansion"] or d["stop_visible_chart_temperature"]!=.0098:
        raise ValueError("Require 9.8 MeV collision endpoint and original kinetic observable")
    q=np.asarray(e["comoving_pivots"])
    v=np.asarray(e["control_volume"])
    f0=np.asarray(e["reference_grid_occupation"])
    def kinetic(expansion):
        p=e["dark_chart_D0"]*q*np.exp(-expansion)
        m=e["fermion_mass"]
        return p*p/(np.hypot(m,p)+m)
    K=kinetic(e["terminal_expansion"])
    w=kinetic(e["observable_expansion"])*expit(np.log(np.maximum(q,1e-200)/32.)/.18)
    fs=[f0]+[f0+np.asarray(t["cell_number_increment"])/v
              for t in (e["frozen_trajectory"],*e["trajectories"])]
    gs,rows=zip(*(fit(v,K,f) for f in fs),strict=True)
    direct=np.array([v@(w*(f-f0)) for f in fs])
    closed=np.array([v@(w*(g-gs[0])) for g in gs])
    for f,g,row in zip(fs,gs,rows,strict=True):
        row.update(real_grid_warm=float(v@(w*f)),thermal_grid_warm=float(v@(w*g)),
                   tail_relative_entropy=float(v@(relative_entropy(f,g)*(q>=32.))),
                   absolute_weighted_shape_difference=float(v@abs(f-g)))
    f_delta=direct[-1]-direct[1]
    g_delta=closed[-1]-closed[1]
    return dict(radial=radial,input_sha256=sha256(raw).hexdigest(),
                states=dict(zip(("free","frozen","live"),rows,strict=True)),
                projected_grid_warm_increment_from_free=direct.tolist(),
                thermal_grid_warm_increment_from_free=closed.tolist(),
                thermal_over_grid_warm_increment=(closed[1:]/direct[1:]).tolist(),
                projected_grid_live_minus_frozen_warm=f_delta,
                thermal_grid_live_minus_frozen_warm=g_delta,
                thermal_over_grid_warm_live_minus_frozen=g_delta/f_delta,
                original_event_warm_increment_at_terminal=[d["frozen_increment"][-1],d["finite_increment"][0][-1]])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("profiles",nargs=2,type=Path)
    a=p.parse_args()
    print(json.dumps(dict(scope=__doc__,rows=[audit(x,n) for x,n in zip(a.profiles,(512,1024),strict=True)]),
                     indent=2,allow_nan=False))
