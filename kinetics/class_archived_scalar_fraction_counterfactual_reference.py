"""Native conditional CLASS response to reweighting an archived scalar shape."""
import argparse
import json
from decimal import Decimal
from pathlib import Path
import re

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from archived_class_pressure_balanced_reference import read,at

FRACTIONS={"000":0.,"0002":.002,"001":.01,"010":.10,"050":.50,"all":1.}
OMEGA_B=.02237


def _fraction_partitions(om,codes):
    """Validate the existing binary64 density split without changing its floor."""
    if not np.isfinite(om) or om<=1e-8:
        raise ValueError("total dark density must resolve the retained component")
    parts={}
    previous=0.
    for a in sorted(set(codes)|{"000"},key=FRACTIONS.__getitem__):
        f=FRACTIONS[a]
        ideal=om*(1.-f)
        cd=max(ideal,1e-8)
        scalar=om-cd
        actual=scalar/om
        if f!=0.:
            if (f<1. and ideal<1e-8) or not previous<actual<=1.:
                raise ValueError(f"{a}: scalar fraction is clamped or not distinct at this dark density")
            previous=actual
        parts[a]=(cd,scalar)
    return parts


def case_name(a,raw=False):
    return f"scalar_fraction_{a}"+("_raw" if raw else "_smooth")


def _replace_config_field(s,key,value,expected=None):
    """Replace one complete producer field, never text inside a path."""
    matches=list(re.finditer(rf"(?m)^{re.escape(key)} = ([^\n]+)$",s))
    if len(matches)!=1 or (expected is not None and matches[0].group(1)!=str(expected)):
        raise ValueError(f"expected one matching CLASS config field: {key}")
    match=matches[0]
    return s[:match.start()]+f"{key} = {value}"+s[match.end():]


def _raw_config(s,fine,out):
    s=_replace_config_field(s,"ncdm_psd_filenames",fine/"scalar.dat",out/"scalar-balanced.dat")
    for key,old,new in (
        ("ncdm_N_momentum_bins",128,160),
        ("ncdm_maximum_q",96,"63.8376753507014"),
        ("l_max_ncdm",10,14),
        ("ncdm_fluid_trigger_tau_over_tau_k",12,20)):
        s=_replace_config_field(s,key,new,old)
    return s


def prepare(out,fine):
    from archived_class_scalar_tracer_reference import (
        generate,_tracer_cases,_tracer_outputs,_preflight_destinations)
    cases=[(a,f,raw,case_name(a,raw)) for a,f in FRACTIONS.items()
           for raw in ((False,True) if a in ("001","010") else (False,))]
    short=[(case_name(a),f"scalar_fraction_{a}_raw_short") for a in ("050","all")]
    destinations=_tracer_outputs(out,_tracer_cases(fine,out))
    destinations += [out/(name+".ini") for _,_,_,name in cases]
    destinations += [out/(name+".ini") for _,name in short]
    _preflight_destinations(fine,destinations)
    values=generate(fine,out,validate_dark_density=lambda om: _fraction_partitions(om,FRACTIONS))
    om=values["dark_density_omega_h2"]
    partitions=_fraction_partitions(om,FRACTIONS)
    base=(out/"scalar_tracer_smooth128_wide_sync.ini").read_text()
    ref="scalar_tracer_smooth128_wide_sync"
    paths=[]
    for a,f,raw,name in cases:
        s=_replace_config_field(base,"root",f"{out}/{name}_",f"{out}/{ref}_")
        c,scalar=partitions[a]
        if f==0.:
            s=_replace_config_field(s,"omega_cdm",f"{om:.17g}")
            s=s[:s.index("\nomega_cdm = ")+1]+f"omega_cdm = {om:.17g}\nk_min_tau0 = 100\n"
        else:
            s=_replace_config_field(s,"omega_cdm",f"{c:.17g}")
            s=_replace_config_field(s,"omega_ncdm",f"{scalar:.17g}")
        if raw:
            s=_raw_config(s,fine,out)
        p=out/(name+".ini")
        p.write_text(s)
        paths.append(str(p))
    for old,n in short:
        s=_replace_config_field((out/(old+".ini")).read_text(),"root",f"{out}/{n}_",f"{out}/{old}_")
        s=_raw_config(s,fine,out)
        s=_replace_config_field(s,"P_k_max_h/Mpc",1,12)
        s=_replace_config_field(s,"k_per_decade_for_pk",25,14)
        f=out/(n+".ini")
        f.write_text(s)
        paths.append(str(f))
    return dict(generated_inputs=paths,dark_density_omega_h2=om,
                actual_scalar_fractions={a:s/om for a,(_,s) in partitions.items()})


def transfer(out,case,i,z,k):
    p=out/f"{case}_00_z{i}_tk.dat"
    with p.open() as f:
        tokens=re.findall(r"\bredshift z=(\S+)",f.readline())
        # CLASS prints the redshift with %g; compare its complete numeric token.
        # Decimal avoids rounding a distinct decimal redshift to the requested one.
        if (len(tokens)!=1 or
            re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?",tokens[0]) is None or
            Decimal(tokens[0])!=Decimal(str(z))):
            raise ValueError(f"{p}: transfer redshift does not match requested z={z}")
        headers=[x for x in f if x.startswith("#") and "d_b" in x and "d_cdm" in x]
    a=np.loadtxt(p,ndmin=2)
    k=np.asarray(k,dtype=float)
    if (a.shape[0]<2 or a.shape[1]<2 or not np.all(np.isfinite(a)) or
        np.any(a[:,0]<=0.) or np.any(np.diff(a[:,0])<=0.)):
        raise ValueError(f"{p}: invalid transfer table or k grid")
    if (len(headers)!=1 or re.fullmatch(r"#\s*1:k\s+\(h/Mpc\)(?:\s+[1-9][0-9]*:[^\s:]+)*\s*",headers[0]) is None):
        raise ValueError(f"{p}: invalid or ambiguous CLASS transfer column header")
    pairs=re.findall(r"([0-9]+):(\S+)",headers[0])
    names={name:int(idx)-1 for idx,name in pairs}
    if ([int(idx) for idx,_ in pairs]!=list(range(1,a.shape[1]+1)) or
        len(names)!=len(pairs) or not {"d_b","d_cdm"}<=names.keys()):
        raise ValueError(f"{p}: inconsistent or duplicate CLASS transfer columns")
    if (k.ndim!=1 or k.size==0 or not np.all(np.isfinite(k)) or
        np.any(k<=0.) or np.min(k)<a[0,0] or np.max(k)>a[-1,0]):
        raise ValueError(f"{p}: requested k outside finite positive transfer domain")
    v=PchipInterpolator(np.log(a[:,0]),a[:,1:],axis=0,extrapolate=False)(np.log(k))
    if not np.all(np.isfinite(v)):
        raise ValueError(f"{p}: nonfinite interpolated transfer")
    return [v[:,names[key]-1] if key in names else None for key in ("d_b","d_cdm","d_ncdm[0]")]


def analyze(out,codes,raw_codes,fine,*,allow_legacy_density_only=False):
    import math

    density_key="omega_h2_from_retained_rest_count"
    def unique_keys(pairs):
        result={}
        for key,value in pairs:
            if key in result:
                raise ValueError("duplicate manifest key: "+key)
            result[key]=value
        return result

    def positive_number(row,key):
        value=row.get(key)
        if type(value) not in (int,float):
            raise ValueError("manifest requires numeric "+key)
        try:
            value=float(value)
        except OverflowError as exc:
            raise ValueError("unrepresentable manifest "+key) from exc
        if not math.isfinite(value) or value<=0.:
            raise ValueError("manifest requires finite positive "+key)
        return value

    p=json.loads((fine/"manifest.json").read_text(),object_pairs_hook=unique_keys)
    components=p.get("components") if isinstance(p,dict) else None
    # The earlier synthetic density-only fixture remains an explicit API-only
    # opt-in, never a fallback for a malformed native producer manifest.
    legacy=(allow_legacy_density_only is True and isinstance(p,dict) and
            set(p)=={"components"} and isinstance(components,list) and
            len(components)==1 and isinstance(components[0],dict) and
            set(components[0])=={density_key})
    if legacy:
        retained=positive_number(components[0],density_key)
    else:
        if not isinstance(components,list) or len(components)!=2:
            raise ValueError("manifest requires exactly stable and scalar components")
        densities,factors=[],[]
        for row,(name,mass) in zip(components,(("stable.dat",20e6),("scalar.dat",86.))):
            if not isinstance(row,dict) or row.get("file")!=name:
                raise ValueError("manifest component identity/order differs from PSD exporter")
            if positive_number(row,"mass_eV")!=mass:
                raise ValueError("manifest mass differs from PSD exporter")
            count=positive_number(row,"rest_number_per_today_Tgamma_cube")
            density=positive_number(row,density_key)
            factor=density/count/mass
            if not math.isfinite(factor) or factor<=0.:
                raise ValueError("manifest count-to-density factor is not representable")
            densities.append(density)
            factors.append(factor)
        # Same relative serialization tolerance as tracer/pressure generation.
        # Analysis-only: this does not require PSD files or certify absolute
        # normalization, PSD number consistency, or same-run CLASS provenance.
        if not math.isclose(factors[0],factors[1],rel_tol=1e-12,abs_tol=0.):
            raise ValueError("manifest relative count/density conversion mismatch")
        retained=densities[0]
    om=retained+1e-8
    choices=[(a,False) for a in codes]+[(a,True) for a in raw_codes]
    partitions=_fraction_partitions(om,[a for a,_ in choices])

    def power_ratio(numerator,denominator):
        if (not np.all(np.isfinite(numerator)) or not np.all(numerator>0.) or
            not np.all(np.isfinite(denominator)) or not np.all(denominator>0.)):
            raise ValueError("CLASS power inputs must be finite and positive")
        with np.errstate(over="ignore",under="ignore",divide="ignore",invalid="ignore"):
            ratio=numerator/denominator
        if not np.all(np.isfinite(ratio)) or not np.all(ratio>0.):
            raise ValueError("CLASS power ratio is not represented as finite positive values")
        return ratio
    pr=np.array([.1,.3,1.,2.,4.,8.,10.])
    k=np.unique(np.r_[np.geomspace(.03,12.,90),pr])
    q=np.searchsorted(k,pr)
    p0=case_name("000")
    rows=[]
    for i,z in enumerate((0,5,20),1):
        A=at(read(out,p0,i),k)
        b0,c0,_=transfer(out,p0,i,z,k)
        with np.errstate(over="ignore",invalid="ignore"):
            total0=OMEGA_B*b0+om*c0
        if not np.all(np.isfinite(total0)) or not np.all(total0<0.):
            raise ValueError(f"z={z}: baseline matter contrast must be finite and negative")
        d={}
        for a,israw in choices:
            n=case_name(a,israw)
            cd,scalar=partitions[a]
            frac=scalar/om
            P=power_ratio(at(read(out,n,i),k),A)
            b,c,s=transfer(out,n,i,z,k)
            if s is None:
                raise ValueError(f"{n}, z={z}: scalar transfer is missing")
            with np.errstate(over="ignore",invalid="ignore"):
                cold=OMEGA_B*b+om*c
            if not np.all(np.isfinite(cold)) or np.any(cold==0.):
                raise ValueError(f"{n}, z={z}: cold matter contrast must be finite and nonzero")
            with np.errstate(over="ignore",under="ignore",divide="ignore",invalid="ignore"):
                growth=cold/total0
                weight=1.+scalar*(s-c)/cold
                signed=growth*weight
            if not all(np.all(np.isfinite(v)) for v in (growth,weight,signed)):
                raise ValueError(f"{n}, z={z}: nonfinite growth or matter weighting")
            mask=P[q]>.05
            with np.errstate(over="ignore",under="ignore",divide="ignore",invalid="ignore"):
                error=abs((signed[q][mask]**2)/P[q][mask]-1.)
            if not np.all(np.isfinite(error)):
                raise ValueError(f"{n}, z={z}: nonfinite synchronous power comparison")
            half=np.where((P[:-1]>.5)&(P[1:]<=.5))[0]
            p_half=None if not len(half) else float(brentq(
                lambda x: float(power_ratio(at(read(out,n,i),np.array([x])),
                                             at(read(out,p0,i),np.array([x])))[0])-.5,
                k[half[0]],k[half[0]+1]))
            d[n]=dict(actual_scalar_fraction=frac,
                total_linear_power_ratio=P[q].tolist(),
                change_in_cold_and_baryon_growth_amplitude=growth[q].tolist(),
                direct_matter_weighting_amplitude=weight[q].tolist(),
                synchronous_weighted_vs_native_power_ratio_max_error_probes_above_0p05=
                    float(max(error,default=0.)),
                probes_below_0p05_count=int(np.count_nonzero(P[q]<=.05)),
                first_bracketed_power_half_h_per_Mpc=p_half,
                dense_power_ratio=[float("%.8g"%v) for v in P])
        small=[case_name(a) for a in ("0002","001") if case_name(a) in d]
        slopes={}
        for n in small:
            frac=d[n]["actual_scalar_fraction"]
            if not np.isfinite(frac) or frac<=0.:
                raise ValueError(f"{n}, z={z}: small scalar fraction is not resolved")
            with np.errstate(over="ignore",under="ignore",divide="ignore",invalid="ignore"):
                slope=np.log(np.asarray(d[n]["total_linear_power_ratio"]))/frac
            if not np.all(np.isfinite(slope)):
                raise ValueError(f"{n}, z={z}: nonfinite small-fraction log-power slope")
            slopes[n]=slope.tolist()
        rows.append(dict(z=z,k_h_per_Mpc=pr.tolist(),dense_k_grid_h_per_Mpc=[float("%.8g"%v) for v in k],
                         finite_small_fraction_log_power_slopes=slopes,cases=d))
    result=dict(omega_dark=om,omega_b=OMEGA_B,rows=rows,
       scope="Counterfactual frozen scalar shape, fixed total dark density and adiabatic CLASS histories. Nominal tags use the existing cold-density floor; all is a floor-limited case, not necessarily close to unit scalar fraction. The reported actual_scalar_fraction is computed from the manifest partition, not verified CLASS run provenance. These are conditional responses, not a determination of the physical low-reheat production fraction. Growth/weight decomposition uses the synchronous late matter contrasts, not a fit or a Ly-alpha comparison.")
    if legacy:
        result["scope"]+=" Legacy density-only input explicitly selected; producer metadata unverified."
    return result

def check_large_fraction(out,names):
    def ratio(file,cold,k):
        numerator,denominator=at(file,k),at(cold,k)
        if (not np.all(np.isfinite(numerator)) or not np.all(numerator>0.) or
            not np.all(np.isfinite(denominator)) or not np.all(denominator>0.)):
            raise ValueError("CLASS large-fraction powers must be finite and positive")
        with np.errstate(over="ignore",under="ignore",divide="ignore",invalid="ignore"):
            value=numerator/denominator
        if not np.all(np.isfinite(value)) or not np.all(value>0.):
            raise ValueError("CLASS large-fraction power ratio must be represented as finite positive values")
        return value

    result=[]
    k=np.geomspace(.04,.85,150)
    probes=np.array([.08,.10,.15,.2,.3,.5])
    for i,z in enumerate((0,5,20),1):
        cold=read(out,case_name("000"),i)
        lines=[]
        for a in names:
            files=[read(out,case_name(a),i),read(out,f"scalar_fraction_{a}_raw_short",i)]
            R=[ratio(v,cold,k) for v in files]
            half=[]
            for r,file in zip(R,files):
                jj=np.flatnonzero((r[:-1]>.5)&(r[1:]<=.5))
                if r[0]<=.5 or len(jj)!=1:
                    raise ValueError(f"{z=}, {a=}: expected one sampled downward half-power bracket starting above half power")
                j=jj[0]
                v=brentq(lambda p: float(ratio(file,cold,[p])[0]-.5),k[j],k[j+1])
                half.append(v)
            positive=R[0]>.05
            lines.append(dict(model=a,first_matter_power_half_smooth_then_raw_h_per_Mpc=half,
                half_scale_fractional_shift=half[1]/half[0]-1.,
                k_probe_h_per_Mpc=probes.tolist(),
                native_ratio_smooth_then_raw=[ratio(v,cold,probes).tolist() for v in files],
                max_absolute_power_ratio_difference_above_0p05=float(np.max(abs(R[0]-R[1])[positive]))))
        result.append(dict(z=z,controls=lines))
    return dict(rows=result,scope="Use matched dark total with original scalar momentum shape; short raw and wide smoothed native tests compare around first P/P_CDM=.5. The model names are nominal file tags; this receipt does not verify their realized scalar fractions or same-run density provenance. No claim about extremely small, numerically unresolved large-k power.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("fine",type=Path)
    p.add_argument("--prepare",action="store_true")
    p.add_argument("--large-fraction-controls",nargs="+",choices=["050","all"])
    p.add_argument("--codes",nargs="+",default=["001","010","050","all"])
    p.add_argument("--raw-codes",nargs="*",default=[])
    a=p.parse_args()
    out=a.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    if a.prepare:
        result=prepare(out,a.fine.resolve())
    elif a.large_fraction_controls:
        result=check_large_fraction(out,a.large_fraction_controls)
    else:
        result=analyze(out,a.codes,a.raw_codes,a.fine)
    print(json.dumps(result,indent=2,allow_nan=False))
