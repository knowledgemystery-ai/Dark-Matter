"""Number-conserving relic proxies, not a prediction with depletion."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import constants
from scipy.optimize import brentq

from late_radiation_background_reference import TabulatedRadiation
from residual_visible_pair_production_reference import interval
from sm_dark_entropy_exchange_reference import StandardModel
from three_species_decay_onsager_reference import m,mp


def conversion(table,T0=2.72548):
    T0=_finite_scalar(T0,"CMB temperature",positive=True)
    data=np.loadtxt(table,ndmin=2)
    if data.shape[1]!=3 or len(data)<2 or not np.all(np.isfinite(data)):
        raise ValueError("radiation table requires at least two finite three-column rows")
    t,gs,gr=data.T
    if t[0]!=0. or np.any(t[1:]<=t[:-1]) or np.any(gs<=0.) or np.any(gr<=0.):
        raise ValueError("radiation table requires a zero endpoint, increasing temperatures and positive degrees of freedom")
    g=float(gs[0])
    try:
        with np.errstate(over="ignore",under="ignore",invalid="ignore"):
            entropy=2*np.pi**2/45*g*(constants.k*T0/(constants.hbar*constants.c))**3
            H100=100000./(1e6*constants.parsec)
            critical=3*H100**2/(8*np.pi*constants.G)
            unit=1e9*constants.e/constants.c**2
            result=dict(CMB_temperature_K=T0,late_standard_model_entropy_degrees=g,
                        entropy_cm3=entropy/1e6,critical_kg_per_m3_over_h2=critical,
                        Omega_h2_per_GeV_times_yield=entropy*unit/critical)
    except OverflowError as exc:
        raise ValueError("relic conversion is not representable") from exc
    if not all(np.isfinite(v) and v>0. for v in result.values()):
        raise ValueError("relic conversion must be finite, positive and representable")
    return result


def _finite_scalar(value,name,positive=False):
    if isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,float,np.integer,np.floating)):
        raise ValueError(f"{name} must be a real numeric scalar")
    try:
        value=float(value)
    except (OverflowError,ValueError) as exc:
        raise ValueError(f"{name} must be representable") from exc
    if not np.isfinite(value) or (positive and value<=0.):
        raise ValueError(f"{name} must be finite" + (" and positive" if positive else ""))
    return value


def _retained_pair(values):
    # Preserve the existing positional contract: scalar, stable fermion.
    # Shape/type checks cannot authenticate the upstream species identity.
    if not isinstance(values,(list,tuple,np.ndarray)) or len(np.shape(values))!=1 or len(values)!=2:
        raise ValueError("retained yields must be a two-element vector")
    pair=np.array([_finite_scalar(v,"retained yield") for v in values])
    if np.any(pair<0.):
        raise ValueError("retained yields must be nonnegative")
    return pair


def proxy(y,factor):
    y=_retained_pair(y)
    factor=_finite_scalar(factor,"conversion factor",positive=True)
    with np.errstate(over="ignore",under="ignore",invalid="ignore"):
        weights=factor*np.array([mp,m])
        val=weights*y
    if not np.all(np.isfinite(weights)) or np.any(weights<=0.) or not np.all(np.isfinite(val)) or np.any((y>0.) & (val==0.)):
        raise ValueError("conditional Omega must be finite and representable")
    return val.tolist()


def archives(eos,rows,factor,reference=.120):
    factor=_finite_scalar(factor,"conversion factor",positive=True)
    reference=_finite_scalar(reference,"density reference",positive=True)
    out=[]
    for label,r in rows:
        y=_retained_pair(r["final_counts_div_initial_visible_entropy"])
        initial=_finite_scalar(r["initial_visible_T_GeV"],"initial temperature",positive=True)
        final=_finite_scalar(r["final_visible_temperature_GeV"],"final temperature",positive=True)
        s0=_finite_scalar(eos.state(initial)[2],"initial entropy",positive=True)
        visible=r["visible_bath_feedback"]
        delta=_finite_scalar(visible["visible_comoving_entropy_change"],"visible entropy change")
        entropy_factor=_finite_scalar(1+delta/s0,"visible entropy ratio",positive=True)
        with np.errstate(over="ignore",under="ignore",invalid="ignore",divide="ignore"):
            normalized=y/entropy_factor
        if not np.all(np.isfinite(normalized)) or np.any((y>0.) & (normalized==0.)):
            raise ValueError("entropy-normalized yields must be finite and representable")
        val=proxy(normalized,factor)
        stable=_finite_scalar(val[1],"stable Omega",positive=True)
        ratio=_finite_scalar(stable/reference,"stable proxy over reference",positive=True)
        depletion=0. if stable<=reference else 1.-reference/stable
        out.append(dict(archive=label,final_visible_temperature_GeV=final,
                        yield_per_retained_species=normalized.tolist(),visible_entropy_ratio=entropy_factor,
                        conditional_Omega_h2=val,stable_proxy_over_Planck=ratio,
                        stable_depletion_fraction_if_no_extra_dilution=depletion))
    if not out:
        raise ValueError("at least one archive row is required")
    return out


def sweep(table,factor):
    bg=TabulatedRadiation(table,.020)
    def sample(T,order=(8,18,14),time=5):
        d,h=interval(bg,.001,T,order,time)
        return proxy((h,d+h),factor)
    samples=[]
    for T in (.003,.005,.007,.009,.012,.015,.018,.020,.024,.03,.05):
        o=sample(T)
        samples.append(dict(T_R_GeV=T,conditional_Omega_h2=o))
    if not np.all(np.diff([q["conditional_Omega_h2"][1] for q in samples])>0):
        raise ValueError("stable proxy must be strictly increasing on the sampled grid")
    bracket=next(((a,b) for a,b in zip(samples,samples[1:])
                  if a["conditional_Omega_h2"][1]<.120<b["conditional_Omega_h2"][1]),None)
    if bracket is None:
        raise ValueError("no strict sampled bracket for the stable reference")
    a,b=bracket
    T=brentq(lambda u:sample(u)[1]-.120,a["T_R_GeV"],b["T_R_GeV"],xtol=3e-9)
    fine=sample(T,(11,28,18),8)
    if not abs(fine[1]/.120-1.)<3e-5:
        raise ValueError("fine stable proxy fails the existing relative root tolerance")
    return dict(rows=samples,vacuum_only_nominal_T_reheat_for_Planck_stable_count_GeV=T,
                fine_proxy_at_nominal_T=fine,
                scope="prescribed radiation, vacuum direct+prompt pair production only; no inverse/depletion or visible feedback")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("eos");p.add_argument("radiation");p.add_argument("archives",nargs="+")
    p.add_argument("--no-sweep",action="store_true")
    a=p.parse_args()
    c=conversion(a.radiation)
    f=c["Omega_h2_per_GeV_times_yield"]
    files=[(Path(x).name,json.loads(Path(x).read_text())["rows"][-1]) for x in a.archives]
    result=dict(conversion=c,Planck_cold_dark_matter_Omega_h2_reference=.120,
                at_fixed_archive_counts=archives(StandardModel(a.eos),files,f))
    if not a.no_sweep:
        result["prescribed_vacuum_sweep"]=sweep(a.radiation,f)
    print(json.dumps(result,indent=2,allow_nan=False))
