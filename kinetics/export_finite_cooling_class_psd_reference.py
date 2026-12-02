"""Controlled, positive smoothing of the recorded finite-cooling PSD moments."""
import argparse
import hashlib
import json
import math
import operator
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp

from archived_collisionless_streaming_reference import Background
from conditional_relic_normalization_reference import conversion
from finite_cooling_reheat_portal_reference import TF
from three_species_decay_onsager_reference import m, mp


def checksum(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def smooth(p,n,sigma,grid):
    """Lognormal with median correction enforcing the exact global p²."""
    logp=np.log(p)
    xc=logp-sigma**2
    u=np.linspace(xc.min()-12*sigma,xc.max()+12*sigma,grid)
    lp=logsumexp(np.log(n)-.5*((u[:,None]-xc)/sigma)**2,axis=1)
    f=np.exp(lp-3*u)/(4*np.pi*np.sqrt(2*np.pi)*sigma)
    return np.exp(u),f


def labeled_cases(cases):
    """Preflight the two supported producer histories before writing any tables."""
    if not isinstance(cases, list) or not cases:
        raise ValueError("expected a nonempty list of finite-cooling histories")
    seen=set()
    result=[]
    for case in cases:
        try:
            tmax,tr=case["Tmax_GeV"],case["T_R_GeV"]
            valid=all(type(t) in (int,float) and math.isfinite(t) and t>0 for t in (tmax,tr))
        except (KeyError,TypeError,OverflowError):
            valid=False
        if not valid:
            raise ValueError("finite-cooling temperatures must be positive finite numbers")
        if tmax==tr:
            label="instant"
        elif tmax==5*tr:
            label="ratio5"
        else:
            raise ValueError("unsupported finite-cooling history: expected Tmax=TR or Tmax=5*TR")
        if label in seen:
            raise ValueError(f"duplicate finite-cooling history label: {label}")
        seen.add(label)
        result.append((label,case))
    return result


def epoch_totals(case):
    """Admit the producer's two-epoch, two-species nonnegative JSON tensors."""
    def tensor(key):
        try:
            value=case[key]
            if not isinstance(value,list) or len(value)!=2:
                raise ValueError
            width=None
            for epoch in value:
                if not isinstance(epoch,list) or len(epoch)!=2:
                    raise ValueError
                for bins in epoch:
                    if not isinstance(bins,list) or not bins:
                        raise ValueError
                    if width is None:
                        width=len(bins)
                    if len(bins)!=width or not all(type(x) in (int,float) and math.isfinite(x) and x>=0 for x in bins):
                        raise ValueError
            array=np.asarray(value,dtype=float)
        except (KeyError,TypeError,ValueError,OverflowError):
            raise ValueError(f"invalid finite-cooling epoch tensor: {key}") from None
        return array
    counts=tensor("count_fraction_per_epoch_species_bin")
    moments=tensor("p_over_T_squared_fractional_number_moment_per_epoch_species_bin")
    if counts.shape!=moments.shape:
        raise ValueError("finite-cooling epoch tensor shape mismatch")
    with np.errstate(over="ignore",invalid="ignore"):
        N=counts.sum(axis=0)
        P2=moments.sum(axis=0)
    if not (np.isfinite(N).all() and np.isfinite(P2).all()):
        raise ValueError("nonfinite finite-cooling epoch totals")
    return N,P2


def validate_prompt_metadata(raw,cases):
    """Admit the producer's anchor, ordered species and positive abundances."""
    anchor=raw.get("anchor_temperature_GeV")
    if not (type(anchor) in (int,float) and anchor==TF):
        raise ValueError("prompt anchor temperature does not match the shared producer TF")
    if raw.get("species_order")!=["86 eV scalar","stable fermion"]:
        raise ValueError("prompt species order does not match the producer")
    for _,case in cases:
        species=case.get("species")
        if not (isinstance(species,list) and len(species)==2 and
                all(isinstance(row,dict) for row in species)):
            raise ValueError("prompt history must contain the two ordered species objects")
        for row in species:
            omega=row.get("Omega_h2")
            if not (type(omega) in (int,float) and 0<omega<=float(np.finfo(float).max)):
                raise ValueError("prompt species abundance must be a positive finite JSON number")


def positive_scalar(value,name):
    """Admit real scalar values from the Background/conversion interface."""
    if isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,float,np.integer,np.floating)):
        raise ValueError(f"{name} must be a positive finite real scalar")
    try:
        value=float(value)
    except (TypeError,ValueError,OverflowError):
        raise ValueError(f"{name} must be a positive finite real scalar") from None
    if not (math.isfinite(value) and value>0.):
        raise ValueError(f"{name} must be a positive finite real scalar")
    return value


def normalization(eos):
    """Check the normalization domain before signed factors can cancel or be squared."""
    b=Background(eos)
    gs0=positive_scalar(b.gs0,"Background.gs0")
    T0=positive_scalar(b.T0,"Background.T0")
    scale=positive_scalar(b.scale(TF),"Background.scale(TF)")
    try:
        value=conversion(eos)["Omega_h2_per_GeV_times_yield"]
    except (KeyError,TypeError):
        raise ValueError("missing Omega_h2_per_GeV_times_yield") from None
    conv=positive_scalar(value,"Omega_h2_per_GeV_times_yield")
    factor=positive_scalar((2*np.pi**2/45)*gs0/conv,"number normalization factor")
    q_factor=positive_scalar(scale*TF/T0,"q_from_p_over_T")
    try:
        q_squared=q_factor**2
    except OverflowError:
        raise ValueError("squared q_from_p_over_T is not representable") from None
    return factor,q_factor,positive_scalar(q_squared,"squared q_from_p_over_T")


def validate_nodes(nodes):
    """Keep NumPy's integer-index protocol, excluding booleans and undersized grids."""
    if isinstance(nodes,(bool,np.bool_)):
        raise ValueError("nodes must be an integer >= 2")
    try:
        nodes=operator.index(nodes)
    except TypeError:
        raise ValueError("nodes must be an integer >= 2") from None
    if nodes<2:
        raise ValueError("nodes must be an integer >= 2")
    return nodes


def prompt_support(allprob,raw_p2,q_squared,factor,omega,mass):
    """Refuse unrepresentable support before applying the existing clipping gates."""
    with np.errstate(over="ignore",under="ignore",invalid="ignore"):
        allp2=raw_p2*q_squared
    if not np.all(np.isfinite(allp2)):
        raise ValueError("scaled squared momentum must be finite")
    keep=(allprob>1e-15)&(allp2>0.)
    with np.errstate(over="ignore",invalid="ignore"):
        total_n,total_p2=allprob.sum(),allp2.sum()
        kept_n=allprob[keep].sum()
        clipped_n,clipped_p2=np.sum(allprob[~keep]),np.sum(allp2[~keep])
    if not (all(np.isfinite(x) for x in (total_n,total_p2,kept_n,clipped_n,clipped_p2))
            and total_p2>0. and kept_n>0.):
        raise ValueError("support sums must be finite with positive retained number and squared momentum")
    if not (clipped_n<1e-12 and clipped_p2/total_p2<1e-11):
        raise ValueError("clipped number or squared momentum exceeds tolerance")
    with np.errstate(over="ignore",under="ignore",divide="ignore",invalid="ignore"):
        p=np.sqrt(allp2[keep]/allprob[keep])
        n=allprob[keep]*(factor*omega/(mass*kept_n))
        p2=p*p
    if not (np.all(np.isfinite(p)) and np.all(p>0.) and np.all(np.isfinite(p2))
            and np.all(p2>0.) and np.all(np.isfinite(n)) and np.all(n>0.)):
        raise ValueError("support momenta and positive weights must be representable")
    with np.errstate(over="ignore",under="ignore",invalid="ignore"):
        expect=[float(n.sum()),float(n@p2)]
    if not all(math.isfinite(x) and x>0. for x in expect):
        raise ValueError("expected number and squared momentum must be finite and positive")
    return p,n,expect,float(clipped_n)


def write(eos,distribution,out,nodes):
    nodes=validate_nodes(nodes)
    raw=json.loads(Path(distribution).read_text())
    if not isinstance(raw,dict):
        raise ValueError("prompt receipt must be an object")
    if raw.get("eos_sha256")!=checksum(eos):
        raise ValueError("distribution EOS SHA-256 mismatch")
    histories=labeled_cases(raw.get("cases"))
    validate_prompt_metadata(raw,histories)
    cases=[(label,case,*epoch_totals(case)) for label,case in histories]
    factor,q_factor,q_squared=normalization(eos)
    root=Path(out)
    # Complete every numerical gate before touching the destination.
    pending=[]
    result=[]
    for val,case,N,P2 in cases:
        for j,(mass,name) in enumerate(((mp,"scalar"),(m,"stable"))):
            omega=case["species"][j]["Omega_h2"]
            p,n,expect,clipped_n=prompt_support(N[j],P2[j],q_squared,factor,omega,mass)
            for sigma in (.10,.14):
                q,f=smooth(p,n,sigma,nodes)
                fr=n.sum()/(4*np.pi*np.trapezoid(q*q*f,q))
                f*=fr
                cs=CubicSpline(q,f)
                targets=(q[:-1,None]*np.array([.8,.5,.2])+q[1:,None]*np.array([.2,.5,.8])).ravel()
                if not (np.min(cs(targets))>0 and 0<f[-1]<f[-2]):
                    raise ValueError("sampled spline positivity or decreasing tail failed")
                evald=[float(4*np.pi*np.trapezoid(q**i*f,q)) for i in (2,4)]
                defect=np.array(evald)/expect-1.
                if not np.max(np.abs(defect))<1e-7:
                    raise ValueError("number or squared momentum drift exceeds tolerance")
                fname=f"{val}-{name}-sigma{sigma:.2f}.dat"
                path=root/fname
                pending.append((path,np.column_stack([q,f])))
                result.append(dict(case=val,species=name,mass_eV=mass*1e9,actual_fixed_count_Omega_h2=omega,
                     file=fname,sha256=None,sigma_ln_q=sigma,
                     expected_number_and_q2_moment_per_Tgamma3=expect,
                     relative_table_trapezoid_defects=defect.tolist(),
                     support_q_min_max=q[[0,-1]].tolist(),clipped_number_fraction=clipped_n,
                     number_weighted_q4_smoothing_factor=float(np.exp(4*sigma*sigma))))
    root.mkdir(parents=True,exist_ok=True)
    for (path,table),record in zip(pending,result):
        np.savetxt(path,table,fmt="%.16e")
        record["sha256"]=checksum(path)
    return dict(eos_sha256=checksum(eos),distribution_sha256=checksum(distribution),q_from_p_over_T=q_factor,
                components=result,scope="Numerical positive moment reconstruction of the recorded bins. It preserves total number and squared momentum, and is not an exact within-bin shape, a transfer computation, or a coupled production history.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("eos")
    p.add_argument("distribution")
    p.add_argument("out")
    p.add_argument("--nodes",type=int,default=5200)
    a=p.parse_args()
    print(json.dumps(write(a.eos,a.distribution,a.out,a.nodes),indent=2,allow_nan=False))
