"""Positive first-order prompt plus spontaneous-pair reconstruction."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from archived_collisionless_streaming_reference import Background
from conditional_relic_normalization_reference import conversion
from export_finite_cooling_class_psd_reference import labeled_cases, smooth, positive_scalar, validate_nodes
from finite_cooling_reheat_portal_reference import TF
from three_species_decay_onsager_reference import mp


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def support(n,p2,target):
    n,p2=np.asarray(n),np.asarray(p2)
    if not (np.all(np.isfinite(n)) and np.all(np.isfinite(p2)) and np.all(n>=0.) and np.all(p2>=0.)):
        raise ValueError("number and squared momentum must be finite and nonnegative")
    if not (np.isfinite(target) and target>=0.):
        raise ValueError("support target must be finite and nonnegative")
    k=(n>1e-15)&(p2>0.)
    with np.errstate(over="ignore",invalid="ignore"):
        total_n,total_p2=n.sum(),p2.sum()
        kept_n=n[k].sum()
        clipped_n,clipped_p2=n[~k].sum(),p2[~k].sum()
    if not (all(np.isfinite(x) for x in (total_n,total_p2,kept_n,clipped_n,clipped_p2)) and kept_n>0.):
        raise ValueError("support sums must be finite with positive retained number")
    if not (clipped_n<1e-12 and clipped_p2<1e-11*total_p2):
        raise ValueError("clipped number or squared momentum exceeds tolerance")
    with np.errstate(over="ignore",under="ignore",divide="ignore",invalid="ignore"):
        q=np.sqrt(p2[k]/n[k])
        weights=target*n[k]/kept_n
    if not (np.all(np.isfinite(q)) and np.all(q>0.) and np.all(np.isfinite(weights)) and
            np.all(weights>=0.) and (target==0. or np.all(weights>0.))):
        raise ValueError("support momenta and weights are not representable")
    return q,weights


def support_target(U,abundance):
    with np.errstate(over="ignore",under="ignore",invalid="ignore"):
        target=U*abundance
    if not (np.isfinite(target) and target>=0. and (abundance==0. or target>0.)):
        raise ValueError("component support target is not representable")
    return target


def paired_histories(a,b):
    """Require one-to-one, ordered identity of the two producer histories."""
    prompt=labeled_cases(a.get("cases"))
    pairs=labeled_cases(b.get("episodes"))
    if len(prompt)!=len(pairs):
        raise ValueError("prompt and pair history counts differ")
    result=[]
    for (label,p),(other,s) in zip(prompt,pairs):
        if label!=other or any(p[k]!=s[k] for k in ("T_R_GeV","Tmax_GeV")):
            raise ValueError("prompt and pair history temperatures differ")
        result.append((label,p,s))
    return result


def finite_json_number(value):
    limit=float(np.finfo(float).max)
    return type(value) in (int,float) and -limit<=value<=limit


def validate_export_metadata(prompt, histories):
    """Check producer labels before selecting the fine mode and scalar species."""
    anchor=prompt.get("anchor_temperature_GeV")
    if not (finite_json_number(anchor) and anchor==TF):
        raise ValueError("prompt anchor temperature does not match the shared producer TF")
    if prompt.get("species_order")!=["86 eV scalar","stable fermion"]:
        raise ValueError("prompt species order does not match the producer")
    for _,p,episode in histories:
        species=p.get("species")
        if not (isinstance(species,list) and len(species)==2 and
                all(isinstance(row,dict) for row in species)):
            raise ValueError("prompt history must contain the two ordered species objects")
        modes=episode.get("modes")
        if not (isinstance(modes,list) and len(modes)==2):
            raise ValueError("pair history must contain exactly two ordered modes")
        for mode,(steps,bins) in zip(modes,((32,42),(64,56))):
            if not (isinstance(mode,dict) and
                    type(mode.get("steps")) is int and mode["steps"]==steps and
                    type(mode.get("incoming_momentum_bins")) is int and mode["incoming_momentum_bins"]==bins and
                    mode.get("epoch_order")==["pre","post"]):
                raise ValueError("pair mode resolution or epoch labels do not match the producer")


def nonnegative_vector(raw):
    return (isinstance(raw,list) and bool(raw) and
            all(finite_json_number(v) and v>=0. for v in raw))


def nonnegative_matrix(raw, rows):
    return (isinstance(raw,list) and len(raw)==rows and
            all(nonnegative_vector(row) and len(row)==len(raw[0]) for row in raw))


def scalar_prompt_tensor(raw):
    if not (isinstance(raw,list) and len(raw)==2 and
            all(nonnegative_matrix(epoch,2) and len(epoch[0])==len(raw[0][0]) for epoch in raw)):
        raise ValueError("prompt epoch/species bins must be rectangular, finite and nonnegative JSON numbers")
    return np.asarray(raw,dtype=float)


def recoil_matrix(raw):
    if not nonnegative_matrix(raw,2):
        raise ValueError("pair recoil epoch bins must be rectangular, finite and nonnegative JSON numbers")
    return np.asarray(raw,dtype=float)


def pair_vacuum_epochs(mode):
    raw=mode.get("new_scalar_omega")
    if not (nonnegative_matrix(raw,2) and len(raw[0])==2):
        raise ValueError("pair abundance must be a finite and nonnegative two-epoch by two-channel matrix")
    return np.asarray(raw,dtype=float)[:,0]


def validated_inputs(p,episode):
    """Validate raw producer cells before any epoch reduction or Background."""
    v=episode["modes"][-1]
    sm=v["new_scalar_recoil_shape"]
    pg=scalar_prompt_tensor(p.get("count_fraction_per_epoch_species_bin"))
    p2=scalar_prompt_tensor(p.get("p_over_T_squared_fractional_number_moment_per_epoch_species_bin"))
    S=recoil_matrix(sm.get("count_fraction_by_epoch"))
    S2=recoil_matrix(sm.get("q2_weighted_count_fraction_by_epoch"))
    if pg.shape!=p2.shape or S.shape!=S2.shape:
        raise ValueError("number and squared momentum bin shapes differ")
    n0=p["species"][0].get("Omega_h2")
    rms=v.get("first_order_mixture_scalar_rms_p_over_TF")
    if not (finite_json_number(n0) and n0>=0. and finite_json_number(rms) and rms>0.):
        raise ValueError("prompt scalar abundance and mixture RMS must be finite JSON numbers in their physical domains")
    coarse,fine=map(pair_vacuum_epochs,episode["modes"])
    positive=fine>0.
    # Same relative gate as the producer and mixture audit reader (#96).
    if np.any(positive):
        with np.errstate(over="ignore",divide="ignore",invalid="ignore"):
            change=np.max(np.abs(coarse[positive]/fine[positive]-1.))
        if not change<.006:
            raise ValueError("pair vacuum abundance resolution disagreement exceeds producer tolerance")
    elif np.any(coarse>0.):
        raise ValueError("zero fine vacuum abundance has no converged coarse comparison")
    with np.errstate(over="ignore",invalid="ignore"):
        pg,p2,S,S2=pg.sum(axis=0)[0],p2.sum(axis=0)[0],S.sum(axis=0),S2.sum(axis=0)
        n1=fine.sum()
        total=n0+n1
    if not (all(np.all(np.isfinite(x)) for x in (pg,p2,S,S2)) and np.isfinite(total)):
        raise ValueError("epoch-reduced scalar bins or abundance are not finite")
    return pg,p2,S,S2,n0,n1,rms


def normalization(eos):
    """Admit physical normalization inputs before cancellation or squaring."""
    bg=Background(eos)
    scale=positive_scalar(bg.scale(TF),"Background.scale(TF)")
    T0=positive_scalar(bg.T0,"Background.T0")
    gs0=positive_scalar(bg.gs0,"Background.gs0")
    try:
        value=conversion(eos)["Omega_h2_per_GeV_times_yield"]
    except (KeyError,TypeError):
        raise ValueError("missing Omega_h2_per_GeV_times_yield") from None
    conv=positive_scalar(value,"Omega_h2_per_GeV_times_yield")
    B=positive_scalar(scale*TF/T0,"q_from_p_over_T")
    denom=positive_scalar(mp*conv,"mass times yield conversion")
    U=positive_scalar((2*np.pi**2/45)*gs0/denom,"number normalization factor")
    return B,U


def run(eos,prompt,pairs,out,nodes):
    nodes=validate_nodes(nodes)
    a,b=[json.loads(f.read_text()) for f in (prompt,pairs)]
    if not (isinstance(a,dict) and isinstance(b,dict)):
        raise ValueError("prompt and pair receipts must be objects")
    esh=sha(eos)
    if not a.get("eos_sha256")==b.get("eos_sha256")==esh:
        raise ValueError("prompt or pair EOS SHA-256 mismatch")
    reference=a.get("reference_sha256")
    if not (isinstance(reference,str) and len(reference)==64 and
            all(c in "0123456789abcdef" for c in reference) and reference==b.get("reference_sha256")):
        raise ValueError("prompt and pair reference SHA-256 missing, invalid or mismatched")
    histories=paired_histories(a,b)
    validate_export_metadata(a,histories)
    for _,_,episode in histories:
        modes=episode.get("modes")
        if not (isinstance(modes,list) and modes and isinstance(modes[-1],dict) and
                isinstance(modes[-1].get("new_scalar_recoil_shape"),dict)):
            raise ValueError("last mode lacks a scalar recoil shape")
    inputs=[validated_inputs(p,episode) for _,p,episode in histories]
    B,U=normalization(eos)
    # Complete all numerical admission checks before publishing any table.
    prepared=[]
    summary=[]
    for (shape,_,_), (pg,p2,S,S2,n0,n1,rms) in zip(histories,inputs):
        q0,g0=support(pg,p2,support_target(U,n0))
        q1,g1=support(S,S2,support_target(U,n1))
        with np.errstate(over="ignore",under="ignore",invalid="ignore"):
            q=np.r_[q0,q1]*B
            q2=q*q
        if not (np.all(np.isfinite(q)) and np.all(q>0.) and
                np.all(np.isfinite(q2)) and np.all(q2>0.)):
            raise ValueError("scaled momentum and squared momentum must be finite and positive")
        n=np.r_[g0,g1]
        source_rms=np.sqrt((n@q2)/n.sum())/B
        if not abs(source_rms/rms-1.)<2e-5:
            raise ValueError("source RMS drift exceeds tolerance")
        for sigma in (.10,.14):
            xx,f=smooth(q,n,sigma,nodes)
            r=n.sum()/(4*np.pi*np.trapezoid(xx*xx*f,xx))
            f*=r
            m2=4*np.pi*np.trapezoid(xx**4*f,xx)
            if not abs(m2/(n@q2)-1.)<1e-7:
                raise ValueError("squared momentum drift exceeds tolerance")
            a1=(xx[:-1,None]*np.array([.8,.5,.2])+xx[1:,None]*np.array([.2,.5,.8])).ravel()
            if not (np.min(CubicSpline(xx,f)(a1))>0 and 0<f[-1]<f[-2]):
                raise ValueError("sampled spline positivity or decreasing tail failed")
            fp=out/f"{shape}-scalar-pair-mix-sigma{sigma:.2f}.dat"
            prepared.append((fp,np.column_stack([xx,f])))
            summary.append(dict(case=shape,species="scalar",file=fp.name,sha256=None,
                actual_fixed_count_Omega_h2=n0+n1,prompt_omega_h2=n0,first_order_pair_omega_h2=n1,
                sigma_ln_q=sigma,reconstruction_anchor_p_over_T_rms=float(source_rms),
                relative_second_moment_defect=float(m2/(n@q2)-1.)))
    # This protects against numerical rejection, not I/O failure or concurrent writers.
    out.mkdir(parents=True,exist_ok=True)
    for (fp,table),row in zip(prepared,summary):
        np.savetxt(fp,table,fmt="%.16e")
        row["sha256"]=sha(fp)
    return dict(eos_sha256=esh,prompt_sha256=sha(prompt),pairs_sha256=sha(pairs),q_from_p_over_T=B,
       components=summary,scope="Positive provisional first-order shape at 1 MeV: prompt sample plus spontaneous pairs before the anchor, no depleted stable source or feedback, no pair reactions after anchor. Normalizes its own counts, not a coupled physical outcome.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for key in ("eos","prompt","pairs","out"):
        p.add_argument(key,type=Path)
    p.add_argument("--nodes",type=int,default=5200)
    a=p.parse_args()
    print(json.dumps(run(a.eos,a.prompt,a.pairs,a.out,a.nodes),indent=2,allow_nan=False))
