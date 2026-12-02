"""Matched precision switches for a focused native CLASS tracer audit."""
import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from finite_cooling_pair_split_tracer_reference import ONE, TWO, PREFIX, fields, split_background, transfer

LABELS={
    "joined_on_l36":PREFIX+"_nfaon_l36_focus_sync",
    "joined_off_l36":PREFIX+"_nfaoff_focus_sync",
    "joined_off_l50":PREFIX+"_nfaoff_l50_focus_sync",
    "split_off_l36":PREFIX+"_split_nfaoff_focus_sync",
    "split_off_l36_rk":PREFIX+"_split_nfaoff_l36_rk_focus_sync",
    "duplicate_on_l36":PREFIX+"_duplicate_on_l36_focus_sync",
    "duplicate_on_l36_rk":PREFIX+"_duplicate_on_l36_rk_focus_sync",
    "joined_on_l36_rk":PREFIX+"_nfaon_l36_rk_focus_sync",
}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def prepare(native,out):
    out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for key,name in LABELS.items():
        seed=TWO if key.startswith("split") else ONE
        d=fields(native/(seed+".ini"))
        l=50 if key.endswith("50") else 36
        af=2 if "_on_" in key else 3
        d.update({"root":str(out/(name+"_")),"z_pk":"20","l_max_ncdm":str(l),
           "k_min_tau0":"24000","k_per_decade_for_pk":"5","ncdm_fluid_approximation":str(af),
           "k_output_values":"2.6944, 6.736"})
        if key.startswith("duplicate"):
            d["N_ncdm"]="2"
            w=float(d["omega_ncdm"])/2
            d["omega_ncdm"]=f"{w:.17g},{w:.17g}"
            for k in ("m_ncdm","T_ncdm","deg_ncdm","use_ncdm_psd_files","ncdm_psd_filenames",
                      "ncdm_quadrature_strategy","ncdm_maximum_q","ncdm_N_momentum_bins"):
                d[k]=d[k]+","+d[k]
        if key.endswith("_rk"):
            d["evolver"]="0"
        ini=out/(name+".ini")
        ini.write_text("".join(f"{k} = {v}\n" for k,v in d.items()))
        rows.append(dict(case=key,config=ini.name,source_psd_sha256=[sha(Path(p)) for p in d["ncdm_psd_filenames"].split(",")],
          lmax=l,ncdm_fluid_approximation=af,explicit_rk=key.endswith("_rk"),k_wavenumber_probes_h_per_Mpc=[4.,10.]))
    return dict(cases=rows,scope="Native fixed shape and normalization. Focused accurate output uses six modes, including exact k4 and k10 h/Mpc. Lmax and absence of fluid approximation are separately recorded.")


def match(native,a,b,only):
    A,B=[fields(native/(LABELS[q]+".ini")) for q in (a,b)]
    if set(A)!=set(B) or {k for k in A if A[k]!=B[k]}!={"root",only}:
        raise ValueError(f"focused tracer INI pair {a}/{b}: expected only root and {only} to differ")


def compare(native,requested):
    if (not isinstance(requested,(list,tuple)) or not requested or
        any(not isinstance(key,str) or key not in LABELS for key in requested) or
        len(set(requested))!=len(requested)):
        raise ValueError("focused tracer requires a nonempty unique list of known cases")
    probes=np.array([4.,10.])
    if {"joined_on_l36","joined_off_l36"}.issubset(requested):
        match(native,"joined_on_l36","joined_off_l36","ncdm_fluid_approximation")
    if {"joined_off_l36","joined_off_l50"}.issubset(requested):
        match(native,"joined_off_l36","joined_off_l50","l_max_ncdm")
    if {"joined_on_l36_rk","duplicate_on_l36_rk"}.issubset(requested):
        A,B=[fields(native/(LABELS[q]+".ini")) for q in ("joined_on_l36_rk","duplicate_on_l36_rk")]
        names=("m_ncdm","T_ncdm","deg_ncdm","use_ncdm_psd_files","ncdm_psd_filenames",
               "ncdm_quadrature_strategy","ncdm_maximum_q","ncdm_N_momentum_bins")
        required={"root","N_ncdm","omega_ncdm",*names}
        if (A.keys()!=B.keys() or not required.issubset(A) or
            A["N_ncdm"]!="1" or B["N_ncdm"]!="2"):
            raise ValueError("focused duplicate INI pair: inconsistent keys or species count")
        if any(A[k]!=B[k] for k in A if k not in (*names,"root","N_ncdm","omega_ncdm")):
            raise ValueError("focused duplicate INI pair: unmatched fixed parameters")
        if any([A[k],A[k]]!=B[k].split(",") for k in names):
            raise ValueError("focused duplicate INI pair: unmatched duplicated parameters")
        parts=B["omega_ncdm"].split(",")
        if len(parts)!=2:
            raise ValueError("focused duplicate INI pair: expected two density entries")
        omega=float(A["omega_ncdm"])
        densities=[float(y) for y in parts]
        if (not np.isfinite(omega) or omega<=0. or
            any(not np.isfinite(y) or y<=0. for y in densities) or
            not all(abs(2*y/omega-1.)<1e-14 for y in densities)):
            raise ValueError("focused duplicate INI pair: each density must be a positive finite half of the joined density")
    wide=native/f"{ONE}_00_z3_tk.dat"
    k,v=transfer(wide,z=20,expected_species=1)
    if probes[0]<k[0] or probes[-1]>k[-1]:
        raise ValueError("focused tracer probes outside wide reference k domain")
    v0=PchipInterpolator(np.log(k),v[:,0],extrapolate=False)(np.log(probes))
    if not np.all(np.isfinite(v0)):
        raise ValueError("nonfinite focused tracer wide reference")
    rows=[]
    for key in requested:
        name=LABELS[key]
        log=(native/(name+".log")).read_text()
        ini=fields(native/(name+".ini"))
        if len(re.findall("evolving mode k=",log))!=6:
            raise ValueError(f"{name}: expected six evolving-mode log entries")
        off="_off_" in key
        switched="switch on ncdm fluid" in log
        if switched==off or ini.get("ncdm_fluid_approximation")!=("3" if off else "2"):
            raise ValueError(f"{name}: inconsistent fluid switch log or INI setting")
        expected_lmax="50" if key.endswith("50") else "36"
        if ini.get("l_max_ncdm")!=expected_lmax:
            raise ValueError(f"{name}: INI hierarchy does not match focused case")
        evolver=ini.get("evolver")
        if ((key.endswith("_rk") and evolver!="0") or
            (not key.endswith("_rk") and evolver not in (None,"1"))):
            raise ValueError(f"{name}: INI evolver does not match focused case")
        expected_species=2 if key.startswith(("split","duplicate")) else 1
        a,b=transfer(native/f"{name}_00_tk.dat",z=20,expected_species=expected_species)
        j=np.searchsorted(a,probes)
        if np.any(j>=len(a)) or not np.array_equal(a[j],probes):
            raise ValueError(f"{name}: missing exact focused tracer k probe")
        x=b[j,:]
        if expected_species==1:
            t=x[:,0]
            f=None
        else:
            bg=native/f"{name}_00_background.dat"
            tab,hot=split_background(bg)
            f=float(np.interp(np.log(21),np.log1p(tab[::-1,0]),hot[::-1]))
            if not (np.isfinite(f) and 0.<f<1.):
                raise ValueError(f"{name}: invalid interpolated focused tracer energy fraction")
            with np.errstate(over="ignore",invalid="ignore"):
                t=x@np.array([1-f,f])
        with np.errstate(over="ignore",invalid="ignore"):
            difference=t-v0
        if not (np.all(np.isfinite(t)) and np.all(np.isfinite(difference))):
            raise ValueError(f"{name}: nonfinite derived focused tracer contrast")
        rows.append(dict(case=key,lmax=int(ini["l_max_ncdm"]),ncdm_fluid_approximation=int(ini["ncdm_fluid_approximation"]),
             native_k=a.tolist(),component_delta_over_cdm=x.tolist(),summed_tracer_delta_over_cdm=t.tolist(),
             hot_energy_fraction=f,explicit_rk=ini.get("evolver")=="0",difference_from_wide_default=difference.tolist()))
    return dict(z=20,probe_k_h_per_Mpc=probes.tolist(),wide_default_reference=v0.tolist(),cases=rows,
        scope="Diagnostic native sensitivity of an extremely subdominant scalar tracer; the configuration switch can be isolated when the matching focused on/off pair is available. Sparse k and tested finite hierarchies, not total matter transfer or full physical convergence.")


def read_history_columns(p):
    """Bind focused history columns to one complete numbered CLASS header."""
    with p.open() as f:
        headers=[line for line in f if re.match(r"^#\s*[0-9]+:",line)]
    if len(headers)!=1:
        raise ValueError(f"{p}: missing or ambiguous CLASS perturbation header")
    header=headers[0][1:].strip()
    marks=list(re.finditer(r"(?:^|\s)([0-9]+):",header))
    labels=[header[m.end():marks[i+1].start() if i+1<len(marks) else len(header)].strip()
            for i,m in enumerate(marks)]
    # Native CLASS calls conformal time 'tau [Mpc]'; retain the bare legacy label.
    labels=["tau" if label=="tau [Mpc]" else label for label in labels]
    keys=("tau","a","delta_cdm","delta_ncdm[0]","cs2_ncdm[0]")
    if ([m.group(1) for m in marks]!=[str(i) for i in range(1,len(labels)+1)] or
        any(not label or ':' in label for label in labels) or len(set(labels))!=len(labels) or
        not all(key in labels for key in keys)):
        raise ValueError(f"{p}: inconsistent or duplicate CLASS perturbation columns")
    table=np.loadtxt(p,ndmin=2)
    if table.shape[1]!=len(labels):
        raise ValueError(f"{p}: CLASS perturbation header/table width mismatch")
    return table[:,[labels.index(key) for key in keys]]


def history(native):
    match(native,"joined_on_l36","joined_off_l36","ncdm_fluid_approximation")
    noms=[LABELS[k] for k in ("joined_on_l36","joined_off_l36")]
    # Pairwise equality alone does not bind either INI to its case label.
    for name,expected_fluid in zip(noms,("2","3")):
        ini=fields(native/(name+".ini"))
        if (ini.get("ncdm_fluid_approximation")!=expected_fluid or
            ini.get("l_max_ncdm")!="36" or
            ini.get("evolver") not in (None,"1")):
            raise ValueError(f"{name}: INI settings do not match focused history case")
    # Use the same focused solver-log admission as compare() for both cases.
    logs=[]
    for name,off in zip(noms,(False,True)):
        try:
            case_log=(native/(name+".log")).read_text()
        except FileNotFoundError as exc:
            raise ValueError(f"{name}: missing focused history solver log") from exc
        if len(re.findall("evolving mode k=",case_log))!=6:
            raise ValueError(f"{name}: expected six evolving-mode log entries")
        if ("switch on ncdm fluid" in case_log)==off:
            raise ValueError(f"{name}: inconsistent focused history fluid switch log")
        logs.append(case_log)
    log=logs[0]
    out=[]
    for i,k in enumerate([2.6944,6.736]):
        filt=re.compile(r"Mode k=([.0-9e+\-]+): switch on ncdm fluid approximation at tau=([.0-9e+\-]+)")
        times=[float(tau) for kn,tau in filt.findall(log) if abs(float(kn)/k-1.)<1e-8]
        if len(times)!=1 or not np.isfinite(times[0]) or times[0]<=0.:
            raise ValueError(f"focused history k={k}: expected one positive finite switch time")
        switch=times[0]
        controls=[]
        for n in noms:
            f=native/f"{n}_00_perturbations_k{i}_s.dat"
            with f.open() as r:
                mode=re.search(r"k = (\S+)",r.readline())
            if mode is None or not abs(float(mode[1])/k-1.)<1e-10:
                raise ValueError(f"{f}: unexpected perturbation k")
            X=read_history_columns(f)
            if (X.shape[0]<2 or not np.all(np.isfinite(X)) or np.any(X[:,:2]<=0.) or
                np.any(X[:,2]>=0.)):
                raise ValueError(f"{f}: invalid perturbation table domain")
            _,j,inverse=np.unique(X[:,0],return_index=True,return_inverse=True)
            if not np.array_equal(X,X[j[inverse]]):
                raise ValueError(f"{f}: conflicting duplicate time samples")
            X=X[j]
            if len(X)<2 or not np.all(np.diff(X[:,1])>0.):
                raise ValueError(f"{f}: invalid scale-factor order")
            with np.errstate(over="ignore",divide="ignore",invalid="ignore"):
                D=X[:,3]/X[:,2]
                P=D*X[:,4]
            if not (np.all(np.isfinite(D)) and np.all(np.isfinite(P))):
                raise ValueError(f"{f}: nonfinite derived perturbation history")
            controls.append((X[:,0],X[:,1],D,X[:,2],P))
        lo=max(x[0][0] for x in controls)
        hi=min(x[0][-1] for x in controls)
        if not (lo*1.001<=switch*.995 and switch*90.<=hi):
            raise ValueError(f"focused history k={k}: switch probes outside common time domain")
        if not controls[1][1][0]<=1/21<=controls[1][1][-1]:
            raise ValueError(f"focused history k={k}: z=20 outside scale-factor domain")
        tau=np.unique(np.r_[np.geomspace(lo*1.001,switch*.995,240),
                       switch*np.array([.999,1.001,1.01,1.1,1.5,2.,4.,10.,30.,90.])])
        ell=np.log(tau)
        def interp(row,idx):
            x,y=np.log(row[0]),row[idx]
            return PchipInterpolator(x,y,extrapolate=False)
        D0,D1=[interp(row,2) for row in controls]
        A=interp(controls[0],1)
        C0,C1=[interp(row,3) for row in controls]
        P0,P1=[interp(row,4) for row in controls]
        with np.errstate(over="ignore",invalid="ignore"):
            diff=D1(ell)-D0(ell)
        before=float(np.max(abs(diff[tau<switch])))
        if not before<1e-5:
            raise ValueError(f"focused history k={k}: excessive preswitch ratio difference")
        ell20=np.interp(np.log(1/21),np.log(controls[1][1]),np.log(controls[1][0]))
        loglo,loghi=np.log(lo),np.log(hi)
        if not loglo<=ell20<=loghi:
            raise ValueError(f"focused history k={k}: z=20 time outside common time domain")
        # Keep the prior round-trip readout, bounded only after the log-domain check.
        q20=np.clip(np.log(np.exp(ell20)),loglo,loghi)
        with np.errstate(over="ignore",divide="ignore",invalid="ignore"):
            cdm_change=C0(ell)/C1(ell)-1.
            cdm_z20=C0(q20)/C1(q20)-1.
        case=dict(k_Mpc_minus1=k,fluid_switch_tau_Mpc=switch,scale_factor_at_switch=float(A(np.log(switch))),
            max_preswitch_ratio_difference=before,tau_probes_in_switch_units=(tau[-10:]/switch).tolist(),
            on_ratio_through_switch=D0(ell[-10:]).tolist(),off_ratio_through_switch=D1(ell[-10:]).tolist(),
            on_pressure_perturbation_over_rho_scalar_and_cdm_delta=P0(ell[-10:]).tolist(),
            off_pressure_perturbation_over_rho_scalar_and_cdm_delta=P1(ell[-10:]).tolist(),
            max_relative_cdm_change_in_switch_probes=float(np.max(np.abs(cdm_change))),
            relative_cdm_change_z20=float(cdm_z20),
            z20_trace_on_off=[float(c(q20)) for c in (D0,D1)])
        if not all(np.all(np.isfinite(value)) for value in case.values()):
            raise ValueError(f"focused history k={k}: nonfinite interpolated diagnostics")
        out.append(case)
    return dict(scope="Matched native time-resolved switch control, same scalar f0 and lmax=36; switch time read from solver logs. Not a tensor hierarchy convergence certificate.",cases=out)


def wider_default(native):
    B=PREFIX+"_wide_higher_sync"
    a,b=[fields(native/(n+".ini")) for n in (ONE,B)]
    if a.keys()!=b.keys():
        raise ValueError("wide comparison: unmatched INI keys")
    D={k:[a[k],b[k]] for k in a if a[k]!=b[k] and k!="root"}
    if set(D)!={"P_k_max_h/Mpc","l_max_ncdm","ncdm_fluid_trigger_tau_over_tau_k"}:
        raise ValueError("wide comparison: unexpected changed INI settings")
    rows=[]
    for i,z in enumerate((0,5,20),1):
        name=lambda c:native/f"{c}_00_z{i}_tk.dat"
        q,u=transfer(name(ONE),z=z,expected_species=1)
        s,v=transfer(name(B),z=z,expected_species=1)
        grid=np.geomspace(.015,10.,501)
        probes=np.array([4.,8.,10.,16.,20.,22.])
        if not (q[0]<=grid[0] and q[-1]>=grid[-1] and
                s[0]<=grid[0] and s[-1]>=max(grid[-1],probes[-1])):
            raise ValueError(f"wide comparison z={z}: overlap or probes outside native k domain")
        I,W=[PchipInterpolator(np.log(x),y[:,0],extrapolate=False) for x,y in ((q,u),(s,v))]
        with np.errstate(over="ignore",invalid="ignore"):
            dif=W(np.log(grid))-I(np.log(grid))
            wide_probes=W(np.log(probes))
        if not (np.all(np.isfinite(dif)) and np.all(np.isfinite(wide_probes))):
            raise ValueError(f"wide comparison z={z}: nonfinite interpolated diagnostic")
        j=int(np.argmax(np.abs(dif)))
        ind=np.flatnonzero((s<22)&(v[:,0]<.5))
        if len(ind):
            m=int(ind[0])
            if not (m and v[m-1,0]>.5):
                raise ValueError(f"wide comparison z={z}: no strict downward half-crossing bracket")
            half=float(np.exp(brentq(lambda r:float(W(r))-.5,np.log(s[m-1]),np.log(s[m]))))
            if not (np.isfinite(half) and half>0.):
                raise ValueError(f"wide comparison z={z}: nonfinite or nonpositive half crossing")
        else:
            half=None
        rows.append(dict(z=z,probes=probes.tolist(),wide_higher_delta_over_cdm=wide_probes.tolist(),
            max_overlap_abs_defect=float(abs(dif[j])),overlap_k_at_max_h_per_Mpc=float(grid[j]),
            absolute_difference_at_k10=float(dif[-1]),wide_fluid_first_half_h_per_Mpc=half))
    return dict(changes=D,data=rows,scope="Closure retained; later switch, higher lmax and wider native k grid changed together. Any half crossing remains numerical and is not a physical transfer cutoff.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("native",type=Path)
    p.add_argument("--prepare",type=Path)
    p.add_argument("--cases",choices=list(LABELS),nargs="+")
    p.add_argument("--time-probe",action="store_true")
    p.add_argument("--wide",action="store_true")
    a=p.parse_args()
    if a.prepare is not None:
        result=prepare(a.native.resolve(),a.prepare.resolve())
    elif a.time_probe:
        result=history(a.native.resolve())
    elif a.wide:
        result=wider_default(a.native.resolve())
    else:
        result=compare(a.native.resolve(),a.cases)
    print(json.dumps(result,indent=2,allow_nan=False))
