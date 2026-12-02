"""Positive first-order prompt plus spontaneous-pair reconstruction."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from archived_collisionless_streaming_reference import Background
from conditional_relic_normalization_reference import conversion
from export_finite_cooling_class_psd_reference import labeled_cases, smooth
from finite_cooling_reheat_portal_reference import TF
from three_species_decay_onsager_reference import mp


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def support(n,p2,target):
    n,p2=np.asarray(n),np.asarray(p2)
    if not (np.all(np.isfinite(n)) and np.all(np.isfinite(p2)) and np.all(n>=0.) and np.all(p2>=0.)):
        raise ValueError("number and squared momentum must be finite and nonnegative")
    k=(n>1e-15)&(p2>0.)
    if not (n[~k].sum()<1e-12 and p2[~k].sum()<1e-11*p2.sum()):
        raise ValueError("clipped number or squared momentum exceeds tolerance")
    return np.sqrt(p2[k]/n[k]),target*n[k]/n[k].sum()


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


def run(eos,prompt,pairs,out,nodes):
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
    bg=Background(eos)
    B=float(bg.scale(TF))*TF/bg.T0
    U=(2*np.pi**2/45)*bg.gs0/(mp*conversion(eos)["Omega_h2_per_GeV_times_yield"])
    # Complete all numerical admission checks before publishing any table.
    prepared=[]
    summary=[]
    for shape,p,s in histories:
        v=s["modes"][-1]
        sm=v["new_scalar_recoil_shape"]
        pg=np.sum(p["count_fraction_per_epoch_species_bin"],axis=0)[0]
        p2=np.sum(p["p_over_T_squared_fractional_number_moment_per_epoch_species_bin"],axis=0)[0]
        S=np.sum(sm["count_fraction_by_epoch"],axis=0)
        S2=np.sum(sm["q2_weighted_count_fraction_by_epoch"],axis=0)
        n0=p["species"][0]["Omega_h2"]
        n1=np.sum(np.array(v["new_scalar_omega"])[:,0])
        q0,g0=support(pg,p2,U*n0)
        q1,g1=support(S,S2,U*n1)
        q=np.r_[q0,q1]*B
        n=np.r_[g0,g1]
        source_rms=np.sqrt((n@(q*q))/n.sum())/B
        if not abs(source_rms/v["first_order_mixture_scalar_rms_p_over_TF"]-1.)<2e-5:
            raise ValueError("source RMS drift exceeds tolerance")
        for sigma in (.10,.14):
            xx,f=smooth(q,n,sigma,nodes)
            r=n.sum()/(4*np.pi*np.trapezoid(xx*xx*f,xx))
            f*=r
            m2=4*np.pi*np.trapezoid(xx**4*f,xx)
            if not abs(m2/(n@(q*q))-1.)<1e-7:
                raise ValueError("squared momentum drift exceeds tolerance")
            a1=(xx[:-1,None]*np.array([.8,.5,.2])+xx[1:,None]*np.array([.2,.5,.8])).ravel()
            if not (np.min(CubicSpline(xx,f)(a1))>0 and 0<f[-1]<f[-2]):
                raise ValueError("sampled spline positivity or decreasing tail failed")
            fp=out/f"{shape}-scalar-pair-mix-sigma{sigma:.2f}.dat"
            prepared.append((fp,np.column_stack([xx,f])))
            summary.append(dict(case=shape,species="scalar",file=fp.name,sha256=None,
                actual_fixed_count_Omega_h2=n0+n1,prompt_omega_h2=n0,first_order_pair_omega_h2=n1,
                sigma_ln_q=sigma,reconstruction_anchor_p_over_T_rms=float(source_rms),
                relative_second_moment_defect=float(m2/(n@(q*q))-1.)))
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
