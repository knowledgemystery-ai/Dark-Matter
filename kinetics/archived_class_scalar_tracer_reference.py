"""Retained low-reheat 86-eV scalar as a subdominant CLASS tracer."""
import argparse
import hashlib
import json
import math
import re
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq
from scipy.ndimage import gaussian_filter1d

from archived_class_manual_momentum_gate_reference import audit


def manifest_densities(path, raw_number):
    """Validate the two-component archived PSD exporter contract."""
    def unique_keys(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("duplicate manifest key: " + key)
            result[key] = value
        return result

    def positive_number(row, key):
        value = row.get(key)
        if type(value) not in (int, float):
            raise ValueError("manifest requires numeric " + key)
        try:
            value = float(value)
        except OverflowError as exc:
            raise ValueError("unrepresentable manifest " + key) from exc
        if not math.isfinite(value) or value <= 0.:
            raise ValueError("manifest requires finite positive " + key)
        return value

    manifest = json.loads(path.read_text(), object_pairs_hook=unique_keys)
    rows = manifest.get("components") if isinstance(manifest, dict) else None
    if not isinstance(rows, list) or len(rows) != 2:
        raise ValueError("manifest requires exactly stable and scalar components")
    densities, counts, factors = [], [], []
    for row, (name, mass) in zip(rows, (("stable.dat", 20e6), ("scalar.dat", 86.))):
        if not isinstance(row, dict) or row.get("file") != name:
            raise ValueError("manifest component identity/order differs from PSD exporter")
        if positive_number(row, "mass_eV") != mass:
            raise ValueError("manifest mass differs from PSD exporter")
        count = positive_number(row, "rest_number_per_today_Tgamma_cube")
        density = positive_number(row, "omega_h2_from_retained_rest_count")
        factor = density / count / mass
        if not math.isfinite(factor) or factor <= 0.:
            raise ValueError("manifest count-to-density factor is not representable")
        densities.append(density)
        counts.append(count)
        factors.append(factor)
    # Both producer rows use the same fac/g0; the PSD normalization is
    # 4*pi*integral(q^2*f dq). Relative-only consistency is not a hash
    # or an independent proof of absolute normalization / run identity.
    table_count = 4. * math.pi * float(raw_number)
    if (not math.isfinite(table_count) or table_count <= 0. or
        not math.isclose(table_count, counts[1], rel_tol=1e-12, abs_tol=0.) or
        not math.isclose(factors[0], factors[1], rel_tol=1e-12, abs_tol=0.)):
        raise ValueError("manifest count/density or scalar PSD number mismatch")
    return tuple(densities)


def _tracer_cases(fine,out):
    psd=out/"scalar-balanced.dat"
    return [
      ("scalar_tracer_smooth128_sync",128,10,12,psd,1,18,96.),
      ("scalar_tracer_smooth256_sync",256,14,20,psd,1,18,96.),
      ("scalar_tracer_raw384_sync",384,14,20,fine/"scalar.dat",1,18,96.),
      ("scalar_tracer_raw160_q638_sync",160,14,20,fine/"scalar.dat",1,18,63.8376753507014),
      ("scalar_tracer_raw160_q638_wide_sync",160,14,20,fine/"scalar.dat",12,14,63.8376753507014),
      ("scalar_tracer_smooth128_wide_sync",128,10,12,psd,12,14,96.),
      ("scalar_tracer_smooth128_wide_delayed_sync",128,14,20,psd,12,14,96.)]


def _tracer_outputs(out,cases):
    return [out/"scalar-balanced.dat"]+[out/(case[0]+".ini") for case in cases]


def _preflight_destinations(fine,destinations):
    """Reject known path conflicts before any generation artifact is written."""
    sources=[fine/name for name in ("stable.dat","scalar.dat","manifest.json")]
    if any(p.is_symlink() or (p.exists() and not p.is_file()) or not p.parent.is_dir()
           for p in destinations):
        raise ValueError("generation requires regular, non-symlink output paths with existing parents")
    resolved=[p.resolve() for p in destinations]
    if (len(set(resolved))!=len(resolved) or
            set(resolved).intersection(p.resolve() for p in sources)):
        raise ValueError("generation requires distinct output paths separate from exports")
    existing_sources=[p for p in sources if p.exists()]
    existing_destinations=[p for p in destinations if p.exists()]
    for i,p in enumerate(existing_destinations):
        if any(p.samefile(q) for q in existing_sources+existing_destinations[:i]):
            raise ValueError("generation output aliases an export or another output")


def generate(fine,out,*,validate_dark_density=None):
    cases=_tracer_cases(fine,out)
    _preflight_destinations(fine,_tracer_outputs(out,cases))
    table=np.loadtxt(fine/"scalar.dat",ndmin=2)
    if (table.shape[0]<3 or table.shape[1]!=2 or
        not np.all(np.isfinite(table)) or np.any(table<=0.)):
        raise ValueError("scalar PSD requires at least three finite positive (q,f) rows")
    q,f=table.T
    u=np.log(q)
    du=np.diff(u)
    if np.any(du<=0.) or not np.ptp(du)<1e-12:
        raise ValueError("scalar PSD requires a strictly increasing uniform log-q grid")
    raw_number=np.trapezoid(q*q*f,q)
    stable,omega=manifest_densities(fine/"manifest.json",raw_number)
    om=stable+1e-8
    if (not np.all(np.isfinite([stable,omega,om])) or stable<=0. or
        omega<=0. or om-omega<=0. or not 0.<omega/om<3e-9):
        raise ValueError("scalar tracer requires finite positive densities and 0 < fraction < 3e-9")
    # The fraction sweep must reject invalid partitions before publication.
    # Standalone tracer callers retain their existing admission contract.
    if validate_dark_density is not None:
        validate_dark_density(om)
    sigma=.055
    g=q*np.exp(-sigma*sigma)
    w=gaussian_filter1d(q**3*f,sigma/(u[1]-u[0]),mode="constant",truncate=10)/g**3
    w+=w.max()*1e-18*np.exp(-g/24)
    smooth_number=np.trapezoid(g*g*w,g)
    if not np.all(np.isfinite([raw_number,smooth_number])) or min(raw_number,smooth_number)<=0.:
        raise ValueError("scalar PSD smoothing number normalization is not finite and positive")
    w*=raw_number/smooth_number
    if not np.all(np.isfinite(w)) or np.any(w<=0.):
        raise ValueError("normalized scalar PSD is not finite and positive")
    moments=[]
    for j in range(5):
        raw=np.trapezoid(q**(j+2)*f,q)
        smooth=np.trapezoid(g**(j+2)*w,g)
        if not np.all(np.isfinite([raw,smooth])) or min(raw,smooth)<=0.:
            raise ValueError("scalar PSD moment is not finite and positive")
        moments.append(float(smooth/raw))
    if (not np.all(np.isfinite(moments)) or min(moments)<=0. or
        not abs(moments[2]-1)<6e-6):
        raise ValueError("scalar PSD smoothing failed the existing pressure-moment gate")
    mid=CubicSpline(g,w)((g[1:]+g[:-1])/2)
    if not np.all(np.isfinite(mid)) or np.min(mid)<=0. or not w[-1]<w[-2]:
        raise ValueError("smoothed scalar PSD failed the existing midpoint or tail gate")
    psd=out/"scalar-balanced.dat"
    # Validate the exact serialized PSD before touching any final output.
    with TemporaryDirectory() as scratch:
        staged=Path(scratch)/psd.name
        np.savetxt(staged,np.c_[g,w],fmt="%.16e")
        result=dict(scalar_density_omega_h2=omega,dark_density_omega_h2=om,
                    scalar_fraction_of_dark_density=omega/om,smoothing_moment_ratios_upto4=moments,
                    psd_sha256=[hashlib.sha256(p.read_bytes()).hexdigest() for p in (fine/"scalar.dat",staged)],
                    smooth_manual_quadratures=audit(staged,[128,256],96.)["results"],
                    raw_manual_quadratures=audit(fine/"scalar.dat",[128,384],96.)["results"],
                    independent_shifted_raw160_moment_control=audit(fine/"scalar.dat",[160],63.8376753507014))
        json.dumps(result,allow_nan=False)
        psd_bytes=staged.read_bytes()
    psd.write_bytes(psd_bytes)
    for name,n,l,trigger,path,kmax,nk,qmax in cases:
        s=f"""output = mPk,dTk
P_k_max_h/Mpc = {kmax}
z_pk = 0,5,20
h = 0.6736
T_cmb = 2.72548
omega_b = 0.02237
A_s = 2.1e-9
n_s = 0.965
tau_reio = 0.054
N_ur = 3.044
gauge = synchronous
background_verbose = 2
thermodynamics_verbose = 0
perturbations_verbose = 3
write background = yes
headers = yes
k_per_decade_for_pk = {nk}
tol_perturbations_integration = 1e-07
root = {out}/{name}_
omega_cdm = {om-omega:.17g}
N_ncdm = 1
m_ncdm = 86
T_ncdm = 1
deg_ncdm = 1
use_ncdm_psd_files = 1
ncdm_psd_filenames = {path}
tol_ncdm = 1e-05
tol_ncdm_bg = 1e-07
omega_ncdm = {omega:.17g}
ncdm_quadrature_strategy = 3
ncdm_maximum_q = {qmax:.17g}
ncdm_N_momentum_bins = {n}
ncdm_fluid_trigger_tau_over_tau_k = {trigger}
l_max_ncdm = {l}
k_min_tau0 = 100
"""
        (out/(name+".ini")).write_text(s)
    return result


def density_ratio(path,z):
    with path.open() as f:
        tokens=re.findall(r"\bredshift z=(\S+)",f.readline())
        # Match the complete numeric token, as in the scalar-fraction reader.
        if (len(tokens)!=1 or
            re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?",tokens[0]) is None or
            Decimal(tokens[0])!=Decimal(str(z))):
            raise ValueError(f"{path}: transfer redshift does not match requested z={z}")
        headers=[x for x in f if x.startswith("#") and "d_ncdm[0]" in x and "d_cdm" in x]
    a=np.loadtxt(path,ndmin=2)
    if (a.shape[0]<2 or a.shape[1]<3 or not np.all(np.isfinite(a)) or
        np.any(a[:,0]<=0.) or np.any(np.diff(a[:,0])<=0.)):
        raise ValueError(f"{path}: invalid transfer table or k grid")
    if (len(headers)!=1 or re.fullmatch(r"#\s*1:k\s+\(h/Mpc\)(?:\s+[1-9][0-9]*:[^\s:]+)*\s*",headers[0]) is None):
        raise ValueError(f"{path}: invalid or ambiguous CLASS transfer column header")
    pairs=re.findall(r"([0-9]+):(\S+)",headers[0])
    cols={name:int(idx)-1 for idx,name in pairs}
    if ([int(idx) for idx,_ in pairs]!=list(range(1,a.shape[1]+1)) or
        len(cols)!=len(pairs) or not {"d_cdm","d_ncdm[0]"}<=cols.keys()):
        raise ValueError(f"{path}: inconsistent or duplicate CLASS transfer columns")
    den=a[:,cols["d_cdm"]]
    if np.any(den>=0.):
        raise ValueError(f"{path}: CDM contrast must be strictly negative")
    with np.errstate(over="ignore",divide="ignore",invalid="ignore"):
        ratio=a[:,cols["d_ncdm[0]"]]/den
    if not np.all(np.isfinite(ratio)):
        raise ValueError(f"{path}: nonfinite scalar/CDM contrast ratio")
    return a[:,0],ratio


def extract(out,cases,anchor=None):
    rows=[]
    for i,z in enumerate((0,5,20),1):
        grid=np.array([.015,.03,.1,.3,.7,1.])
        names=[]
        for x in cases:
            f=out/f"{x}_00_z{i}_tk.dat"
            q,r=density_ratio(f,z)
            if grid.min()<q[0] or grid.max()>q[-1]:
                raise ValueError(f"{f}: requested probes outside transfer k domain")
            interp=PchipInterpolator(np.log(q),r,extrapolate=False)
            values=interp(np.log(grid))
            extra=np.array([2.,4.,8.,10.])
            high=extra[extra<=q.max()]
            ix=np.flatnonzero((r[:-1]>.5)&(r[1:]<=.5))
            first=None if len(ix)==0 else float(np.exp(brentq(
                lambda logk: float(interp(logk))-.5,np.log(q[ix[0]]),np.log(q[ix[0]+1]))))
            names.append(dict(case=x,ratio_at_probes=values.tolist(),
                    first_sample_bracketed_amplitude_half_h_per_Mpc=first,
                    optional_high_k_h_per_Mpc=high.tolist(),
                    optional_high_k_ratio=interp(np.log(high)).tolist(),
                    native_k_h_per_Mpc=q.tolist(),native_delta_scalar_over_delta_cdm=r.tolist()))
        critical=np.array([a["ratio_at_probes"] for a in names])
        spread=np.ptp(critical,axis=0)
        rows.append(dict(z=z,k_h_per_Mpc=grid.tolist(),cases=names,
                         probe_max_variant_spread=float(max(spread))))
    details=[]
    if anchor is not None:
        for c in cases:
            p=out/f"{c}_00_background.dat"
            if (isinstance(anchor,(bool,np.bool_)) or
                not isinstance(anchor,(int,float,np.integer,np.floating)) or
                not np.isfinite(anchor) or anchor<=0.):
                raise ValueError(f"{p}: archive scale factor must be positive and finite")
            with p.open() as f:
                labels=[x for x in f if x.startswith("#") and "rho_ncdm[0]" in x and "conf. time" in x]
            if len(labels)!=1:
                raise ValueError(f"{p}: missing or ambiguous background column header")
            label=labels[0][1:].strip()
            pairs=re.findall(r"(?:^|\s)([0-9]+):\s*(.*?)(?=\s+[0-9]+:|$)",label)
            names=[" ".join(name.split()) for _,name in pairs]
            table=np.loadtxt(p,ndmin=2)
            if (not label.startswith("1:") or table.shape[0]<2 or
                [int(idx) for idx,_ in pairs]!=list(range(1,table.shape[1]+1)) or
                len(names)<5 or len(set(names))!=len(names) or not all(names) or
                names[0]!="z" or names[2]!="conf. time [Mpc]" or names[3]!="H [1/Mpc]" or
                "(.)rho_ncdm[0]" not in names):
                raise ValueError(f"{p}: inconsistent CLASS background columns")
            x=table[:,[0,2,3,names.index("(.)rho_ncdm[0]")]]
            if (not np.all(np.isfinite(x)) or np.any(x[:,0]<=-1.) or
                np.any(x[:,1]<0.) or np.any(np.diff(x[:,1])<0.) or
                x[-1,2]<=0. or x[-1,3]<=0.):
                raise ValueError(f"{p}: invalid background diagnostic values")
            a=-np.log1p(x[:,0])
            # CLASS v3.3.4 samples log(a/a0) up to 0; the terminal z can
            # differ from zero by roundoff in the grid and exp/reciprocal.
            today_z_tol=8.*np.finfo(float).eps*max(1.,abs(a[0]))
            if abs(x[-1,0])>today_z_tol:
                raise ValueError(f"{p}: final background row is not at the present epoch")
            query=np.log(anchor)
            # Compare in scale factor: equivalent log endpoints can round differently.
            amin,amax=1./(1.+x[[0,-1],0])
            if np.any(np.diff(a)<=0.) or anchor<amin or anchor>amax:
                raise ValueError(f"{p}: archive scale factor outside an increasing background domain")
            tau=float(np.interp(query,a,x[:,1]))
            l=(out/(c+".log")).read_text()
            number=r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
            starts=[]
            for line in l.splitlines():
                if "initializing vector at tau=" in line:
                    m=re.fullmatch(rf"Mode k=({number}): initializing vector at tau=({number})",line.strip())
                    if m is None:
                        raise ValueError(f"{c}: malformed CLASS perturbation initialization record")
                    starts.append(m.groups())
            u=np.array(starts,float)
            if (len(u)<=20 or not np.all(np.isfinite(u)) or np.any(u<=0.) or
                not np.isfinite(tau) or tau<=0. or np.min(u[:,1])<=tau):
                raise ValueError(f"{c}: insufficient or invalid post-archive perturbation starts")
            with np.errstate(over="ignore",divide="ignore",invalid="ignore",under="ignore"):
                w=.6736**2*x[-1,3]/x[-1,2]**2
                archive_ktau=float(np.max(u[:,0])*tau)
                start_ktau=float(np.max(u[:,0]*u[:,1]))
            if not np.all(np.isfinite([w,archive_ktau,start_ktau])) or min(w,archive_ktau,start_ktau)<=0.:
                raise ValueError(f"{c}: nonpositive or nonfinite anchor diagnostics")
            details.append(dict(case=c,tau_at_archive_Mpc=tau,
                  largest_mode_k_times_tau_at_archive=archive_ktau,
                  largest_k_times_tau_at_native_perturbation_start=start_ktau,
                  present_NATIVE_energy_density_omega_h2=float(w)))
    return dict(rows=rows,anchor_diagnostics=details,scope="Scalar contrast relative to CDM in the same synchronous adiabatic CLASS run, with dominant stable matter treated as cold. Physical scalar abundance fixed at its tiny retained value. Not a prediction in which the scalar makes all dark matter.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("--fine",type=Path)
    p.add_argument("--compare",nargs="+")
    p.add_argument("--probe-only",action="store_true")
    a=p.parse_args()
    a.out=a.out.resolve()
    a.out.mkdir(parents=True,exist_ok=True)
    if a.compare:
        anchor=None if a.fine is None else json.loads((a.fine/"manifest.json").read_text())["snapshot_a"]
        r=extract(a.out,a.compare,anchor)
        if a.probe_only:
            for row in r["rows"]:
                for case in row["cases"]:
                    del case["native_k_h_per_Mpc"],case["native_delta_scalar_over_delta_cdm"]
    else:
        assert not a.probe_only
        r=generate(a.fine.resolve(),a.out)
    print(json.dumps(r,indent=2,allow_nan=False))
