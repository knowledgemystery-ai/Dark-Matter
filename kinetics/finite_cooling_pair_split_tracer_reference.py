"""Native one-versus-two species test of the same total phase-space input."""
import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

from archived_collisionless_streaming_reference import Background
from class_exact_coordinate_remap_reference import scan
from conditional_relic_normalization_reference import conversion
from export_finite_cooling_class_psd_reference import labeled_cases, smooth
from export_finite_cooling_pair_mixture_reference import support
from three_species_decay_onsager_reference import mp

PREFIX="finite_cooling_pairmix_tracer_ratio5_s14"
ONE=PREFIX+"_sync"
TWO=PREFIX+"_split_sync"
PROMPT="finite_cooling_tracer_ratio5_s14_sync"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fields(path):
    """Parse the producer's single-assignment INI without silent key overwrites."""
    result={}
    for lineno,line in enumerate(path.read_text().splitlines(),1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        key,separator,value=line.partition("=")
        key=key.strip()
        if not separator or not key:
            raise ValueError(f"{path}: invalid INI assignment on line {lineno}")
        if key in result:
            raise ValueError(f"{path}: duplicate INI key {key!r} on line {lineno}")
        result[key]=value.strip()
    return result


def single_species_ini(settings, label):
    """Admit the single file-backed 86 eV species emitted by the native producer."""
    keys=("N_ncdm","m_ncdm","T_ncdm","deg_ncdm","use_ncdm_psd_files",
          "ncdm_psd_filenames","omega_ncdm","ncdm_quadrature_strategy",
          "ncdm_maximum_q","ncdm_N_momentum_bins")
    for key in keys:
        value=settings.get(key,"").strip()
        if not value or "," in value:
            raise ValueError(f"{label}: expected one nonempty value for {key}")
    import re
    def integer(key):
        value=settings[key]
        if not re.fullmatch(r"[+-]?[0-9]+",value):
            raise ValueError(f"{label}: invalid integer {key}")
        return int(value)
    def number(key):
        value=settings[key]
        if not re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?",value):
            raise ValueError(f"{label}: invalid number {key}")
        return float(value)
    for key,expected in (("N_ncdm",1),("use_ncdm_psd_files",1),("ncdm_quadrature_strategy",2)):
        if integer(key)!=expected:
            raise ValueError(f"{label}: incompatible {key}")
    for key,expected in (("m_ncdm",86.),("deg_ncdm",1.),("ncdm_maximum_q",20.)):
        if number(key)!=expected:
            raise ValueError(f"{label}: incompatible {key}")
    for key in ("T_ncdm","omega_ncdm"):
        value=number(key)
        if not (np.isfinite(value) and value>0.):
            raise ValueError(f"{label}: invalid {key}")
    if integer("ncdm_N_momentum_bins")<=0:
        raise ValueError(f"{label}: invalid ncdm_N_momentum_bins")
    # File-name cardinality is not a source identity or same-run proof.


def native_psd_path(settings, directory, name):
    """Require the regular PSD path emitted by the native case producer."""
    # Resolve the directory, not the expected filename: a redirected case
    # file must not make an unrelated target appear to be the expected one.
    expected=directory.resolve(strict=True)/(name+".dat")
    supplied=Path(settings["ncdm_psd_filenames"])
    try:
        actual=supplied.resolve(strict=True)
    except (OSError,RuntimeError,ValueError) as exc:
        raise ValueError(f"{name}: unavailable native PSD path") from exc
    if actual!=expected or not actual.is_file():
        raise ValueError(f"{name}: native PSD path does not match case file")
    # Path integrity is not payload identity, receipt authenticity, or a
    # guarantee that CLASS subsequently consumes these bytes.


def ratio5_fine_mode(raw):
    """Select the producer's ratio5 history and admit its ordered fine mode."""
    cases=dict(labeled_cases(raw.get("episodes")))
    if "ratio5" not in cases:
        raise ValueError("split-tracer requires the ratio5 pair history")
    modes=cases["ratio5"].get("modes")
    if not (isinstance(modes,list) and len(modes)==2):
        raise ValueError("split-tracer requires two ordered pair modes")
    for mode,(steps,bins) in zip(modes,((32,42),(64,56))):
        if not (isinstance(mode,dict) and
                type(mode.get("steps")) is int and mode["steps"]==steps and
                type(mode.get("incoming_momentum_bins")) is int and mode["incoming_momentum_bins"]==bins and
                mode.get("epoch_order")==["pre","post"]):
            raise ValueError("split-tracer pair mode resolution or epoch identity mismatch")
    # These labels do not authenticate recoil payloads or same-run provenance.
    return modes[-1]


def prepare(eos,pair,joined,prompt,dest):
    raw=json.loads(pair.read_text())
    if sha(eos)!=raw["eos_sha256"]:
        raise ValueError("split-tracer EOS SHA-256 mismatch")
    v=ratio5_fine_mode(raw)
    bg=Background(eos)
    qfac=bg.scale(.001)*.001/bg.T0
    fac=(2*np.pi**2/45)*bg.gs0/(mp*conversion(eos)["Omega_h2_per_GeV_times_yield"])
    M=v["new_scalar_recoil_shape"]
    omega=float(np.sum(np.asarray(v["new_scalar_omega"])[:,0]))
    p,w=support(np.sum(M["count_fraction_by_epoch"],axis=0),np.sum(M["q2_weighted_count_fraction_by_epoch"],axis=0),fac*omega)
    q,f=smooth(qfac*p,w,.14,5200)
    f*=w.sum()/(4*np.pi*np.trapezoid(q*q*f,q))
    P=fields(prompt/(PROMPT+".ini"))
    J=fields(joined/(ONE+".ini"))
    single_species_ini(P,"prompt")
    single_species_ini(J,"joined")
    native_psd_path(P,prompt,PROMPT)
    native_psd_path(J,joined,ONE)
    match=("output","P_k_max_h/Mpc","z_pk","h","T_cmb","omega_b","A_s","n_s","tau_reio","N_ur",
           "gauge","omega_cdm","l_max_ncdm","ncdm_fluid_trigger_tau_over_tau_k")
    if not all(P[k]==J[k] for k in match):
        raise ValueError("split-tracer native INI settings mismatch")
    if not abs((float(P["omega_ncdm"])+omega)/float(J["omega_ncdm"])-1.)<1e-13:
        raise ValueError("split-tracer total density mismatch")
    # The scan reads the serialized table. Stage it outside the destination
    # so a failed numerical gate cannot publish or overwrite a benchmark.
    from tempfile import TemporaryDirectory
    fs=dest/"finite_pair_only_ratio5_s14.dat"
    hot=dest/"finite_pair_only_ratio5_s14_remapped.dat"
    if "," in str(hot):
        raise ValueError("split-tracer hot PSD path contains a list separator")
    with TemporaryDirectory() as tmp:
        staged=Path(tmp)/fs.name
        np.savetxt(staged,np.c_[q,f],fmt="%.16e")
        for n in (160,224,320):
            control=scan(staged,n)["best"]
            if 0.<=control["maximum_residual"]<1e-7:
                break
        if not 0.<=control["maximum_residual"]<1e-7:
            raise ValueError("split-tracer external moment gate failed")
        S=control["scale"]
        if not (np.isfinite(S) and S>0.):
            raise ValueError("invalid split-tracer remap scale")
        raw_table=staged.read_bytes()
        mapped=Path(tmp)/hot.name
        np.savetxt(mapped,np.c_[q/S,f],fmt="%.16e")
        mapped_table=mapped.read_bytes()
    P["root"]=str(dest/(TWO+"_"))
    P["N_ncdm"]="2"
    extra={"m_ncdm":86,"T_ncdm":S,"deg_ncdm":1,"use_ncdm_psd_files":1,
           "ncdm_psd_filenames":hot,"omega_ncdm":omega,"ncdm_quadrature_strategy":2,
           "ncdm_maximum_q":20,"ncdm_N_momentum_bins":n}
    for k,v in extra.items():
        P[k]=f"{P[k]},{v}"
    dest.mkdir(parents=True,exist_ok=True)
    fs.write_bytes(raw_table)
    hot.write_bytes(mapped_table)
    (dest/(TWO+".ini")).write_text("".join(f"{k} = {v}\n" for k,v in P.items()))
    return dict(pair_input_record_sha256=sha(pair),raw_hot_psd_sha256=sha(fs),mapped_hot_psd_sha256=sha(hot),
                hot_Omega_h2=omega,hot_momentum_nodes=n,external_hot_grid_screen=control,
                scope="Same scalar f0 split into two equal-mass tracers, not new physics. Native settings and total fixed density match the joined test.")


def indices(p,match):
    with p.open() as f:
        l=next(x for x in f if x.startswith("#") and match in x)
    return {k:int(i)-1 for i,k in re.findall(r"(\d+):(\S+)",l)}


def split_background(p):
    """Admit the native two-species energy table before interpolating weights."""
    # CLASS background labels may contain spaces, unlike transfer labels.
    with p.open() as f:
        headers=[line for line in f if re.match(r"^#\s*[0-9]+:",line)]
    if len(headers)!=1:
        raise ValueError(f"{p}: missing or ambiguous CLASS background header")
    header=headers[0][1:].strip()
    matches=list(re.finditer(r"(?:^|\s)([0-9]+):",header))
    labels=[header[m.end():matches[i+1].start() if i+1<len(matches) else len(header)].strip()
            for i,m in enumerate(matches)]
    x=np.loadtxt(p,ndmin=2)
    if (x.shape[0]<2 or len(labels)!=x.shape[1] or
        [m.group(1) for m in matches]!=[str(i) for i in range(1,x.shape[1]+1)] or
        any(not label or ':' in label for label in labels) or len(set(labels))!=len(labels)):
        raise ValueError(f"{p}: inconsistent or duplicate CLASS background columns")
    keys=("z","(.)rho_ncdm[0]","(.)rho_ncdm[1]")
    species={label for label in labels if "rho_ncdm[" in label}
    if keys[0] not in labels or species!=set(keys[1:]):
        raise ValueError(f"{p}: unexpected CLASS background species labels")
    a=x[:,[labels.index(key) for key in keys]]
    z=a[:,0]
    if (not np.all(np.isfinite(a)) or np.any(z<=-1.) or
        not np.all(z[:-1]>z[1:]) or z[0]<20. or z[-1]>0. or
        np.any(a[:,1:]<=0.)):
        raise ValueError(f"{p}: invalid CLASS background redshift or component energy domain")
    with np.errstate(over="ignore",divide="ignore",invalid="ignore",under="ignore"):
        total=a[:,1]+a[:,2]
        frac=a[:,2]/total
    if (not np.all(np.isfinite(total)) or not np.all(np.isfinite(frac)) or
        np.any(frac<=0.) or np.any(frac>=1.)):
        raise ValueError(f"{p}: unrepresentable CLASS background component fraction")
    return a,frac


def transfer(p, z=None, expected_species=None):
    """Read native CLASS density ratios in species-index order, not header order."""
    from decimal import Decimal
    from itertools import chain
    with p.open() as f:
        first=f.readline()
        if z is not None:
            tokens=re.findall(r"\bredshift z=(\S+)",first)
            if (len(tokens)!=1 or
                re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?",tokens[0]) is None or
                Decimal(tokens[0])!=Decimal(str(z))):
                raise ValueError(f"{p}: transfer redshift does not match requested z={z}")
        headers=[line for line in chain((first,),f) if line.startswith("#") and "d_ncdm[0]" in line and "d_cdm" in line]
    x=np.loadtxt(p,ndmin=2)
    if (x.shape[0]<2 or x.shape[1]<3 or not np.all(np.isfinite(x)) or
        np.any(x[:,0]<=0.) or np.any(np.diff(x[:,0])<=0.)):
        raise ValueError(f"{p}: invalid transfer table or k grid")
    if (len(headers)!=1 or re.fullmatch(r"#\s*1:k\s+\(h/Mpc\)(?:\s+[1-9][0-9]*:[^\s:]+)*\s*",headers[0]) is None):
        raise ValueError(f"{p}: invalid or ambiguous CLASS transfer column header")
    pairs=re.findall(r"([0-9]+):(\S+)",headers[0])
    cols={name:int(i)-1 for i,name in pairs}
    if ([int(i) for i,_ in pairs]!=list(range(1,x.shape[1]+1)) or
        len(cols)!=len(pairs) or "d_cdm" not in cols):
        raise ValueError(f"{p}: inconsistent or duplicate CLASS transfer columns")
    species={name for name in cols if name.startswith("d_ncdm[")}
    count=len(species)
    ordered=[f"d_ncdm[{i}]" for i in range(count)]
    if (not count or species!=set(ordered) or
        (expected_species is not None and count!=expected_species)):
        raise ValueError(f"{p}: unexpected ncdm density species labels")
    den=x[:,cols["d_cdm"]]
    if np.any(den>=0.):
        raise ValueError(f"{p}: CDM contrast must be strictly negative")
    with np.errstate(over="ignore",divide="ignore",invalid="ignore"):
        ratios=np.column_stack([x[:,cols[key]]/den for key in ordered])
    if not np.all(np.isfinite(ratios)):
        raise ValueError(f"{p}: nonfinite scalar/CDM contrast ratio")
    return x[:,0],ratios

def audit(joined,split,prompt,joined_psd,prompt_psd,eos=None):
    extra=split/"finite_pair_only_ratio5_s14.dat"
    A=[]
    for p in (joined_psd,prompt_psd,extra):
        table=np.loadtxt(p,ndmin=2)
        if (table.shape[1]!=2 or table.shape[0]<2 or
            not np.all(np.isfinite(table)) or np.any(table<0.) or
            not np.all(table[:-1,0]<table[1:,0])):
            raise ValueError(f"{p}: invalid split-tracer PSD table")
        A.append(table.T)
    x=np.unique(np.concatenate([a[0] for a in A]))
    dense=[]
    for q,F in A:
        try:
            with np.errstate(over="raise",invalid="raise",divide="raise",under="ignore"):
                y=CubicSpline(q,F,extrapolate=False)(x)
        except FloatingPointError as exc:
            raise ValueError("unrepresentable split-tracer PSD interpolation") from exc
        inside=(x>=q[0])&(x<=q[-1])
        if not np.all(np.isfinite(y[inside])):
            raise ValueError("nonfinite interpolated split-tracer PSD")
        dense.append(np.nan_to_num(y,nan=0.))
    d=np.array(dense)
    err=[]
    with np.errstate(over="ignore",invalid="ignore",divide="ignore",under="ignore"):
        for q in (0,1,2,4):
            num=np.trapezoid(x**(q+2)*abs(d[0]-d[1]-d[2]),x)
            den=np.trapezoid(x**(q+2)*d[0],x)
            if not (np.isfinite(num) and num>=0. and np.isfinite(den) and den>0.):
                raise ValueError("invalid split-tracer PSD moment normalization")
            ratio=float(num/den)
            if not np.isfinite(ratio):
                raise ValueError("nonfinite split-tracer PSD moment error")
            err.append(ratio)
    if not max(err)<2e-7:
        raise ValueError("split-tracer PSD moment gate failed")
    file=split/(TWO+"_00_background.dat")
    a,frac=split_background(file)
    rows=[]
    for i,z in enumerate((0,5,20),1):
        w=float(np.interp(np.log1p(z),np.log1p(a[::-1,0]),frac[::-1]))
        paths=[r/f"{t}_00_z{i}_tk.dat" for r,t in ((joined,ONE),(split,TWO),(prompt,PROMPT))]
        cur=[transfer(p,z,n) for p,n in zip(paths,(1,2,1))]
        kk=np.unique(np.r_[np.geomspace(.015,10,420),[.3,1.,2.,4.,8.,10.]])
        if any(kk[0]<q[0] or kk[-1]>q[-1] for q,_ in cur):
            raise ValueError("split-tracer requested k outside transfer domain")
        ss=[PchipInterpolator(np.log(q),S,axis=0,extrapolate=False)(np.log(kk)) for q,S in cur]
        if not all(np.all(np.isfinite(S)) for S in ss):
            raise ValueError("nonfinite interpolated split-tracer transfer")
        with np.errstate(over="ignore",invalid="ignore"):
            s=ss[1]@np.array([1-w,w])
            e=ss[0][:,0]-s
            prompt_diff=ss[1][:,0]-ss[2][:,0]
        if not all(np.all(np.isfinite(v)) for v in (s,e,prompt_diff)):
            raise ValueError("nonfinite derived split-tracer transfer diagnostic")
        j=int(np.argmax(abs(e)))
        rows.append(dict(z=z,hot_energy_fraction=w,prompt_native_k10=float(ss[2][-1,0]),
            joined_k10=float(ss[0][-1,0]),cold_part_split_k10=float(ss[1][-1,0]),
            hot_part_split_k10=float(ss[1][-1,1]),energy_weighted_split_k10=float(s[-1]),
            joined_minus_split_k10=float(e[-1]),max_abs_joined_minus_split=float(abs(e[j])),
            k_at_max_h_per_Mpc=float(kk[j]),max_prompt_split_vs_separate=float(np.max(abs(prompt_diff)))))
    pressure=None
    if eos is not None:
        bg=Background(eos)
        if not (np.isfinite(bg.T0) and bg.T0>0.):
            raise ValueError("invalid split-tracer EOS temperature normalization")
        pressure=[]
        for row in rows:
            with np.errstate(over="ignore",invalid="ignore",divide="ignore",under="ignore"):
                a=1./(1+row["z"])
                m0=a*mp/bg.T0
                if not (np.isfinite(m0) and m0>0.):
                    raise ValueError("invalid split-tracer EOS mass normalization")
                rho=[]; P=[]; S=[]
                for q,f in A:
                    E=np.hypot(q,m0)
                    rho.append(np.trapezoid(f*q*q*E,q))
                    P.append(np.trapezoid(f*q**4/(3*E),q))
                    S.append(np.trapezoid(f*q**6/(3*E**3),q))
                rho,P,S=map(np.asarray,(rho,P,S))
                h=rho+P
                if (not all(np.all(np.isfinite(v)) for v in (rho,P,S,h)) or
                    np.any(rho<=0.) or np.any(P<=0.) or np.any(S<0.) or np.any(h<=0.)):
                    raise ValueError("invalid split-tracer EOS moment normalization")
                adj=(5*P-S)/(3*h)
                if not (np.all(np.isfinite(adj)) and np.all(adj>0.)):
                    raise ValueError("invalid split-tracer adiabatic speed normalization")
                enthalpy_error=abs(np.average(adj[1:],weights=h[1:])/adj[0]-1.)
                if not (np.isfinite(enthalpy_error) and enthalpy_error<3e-7):
                    raise ValueError("split-tracer enthalpy-weighted speed gate failed")
                w=row["hot_energy_fraction"]
                delta=np.array([row["cold_part_split_k10"],row["hot_part_split_k10"]])
                if not (np.isfinite(w) and 0.<w<1. and np.all(np.isfinite(delta))):
                    raise ValueError("invalid split-tracer pressure weights or contrasts")
                splitp=np.average(adj[1:]*delta,weights=[1-w,w])
                mixed_on_split=adj[0]*row["energy_weighted_split_k10"]
                covariance=w*(1-w)*(adj[2]-adj[1])*(delta[0]-delta[1])
                if not (np.isfinite(splitp) and splitp>0. and np.isfinite(mixed_on_split) and
                        np.isfinite(covariance) and covariance!=0.):
                    raise ValueError("unresolved split-tracer pressure covariance or normalization")
                covariance_error=abs((mixed_on_split-splitp)/covariance-1.)
                ratio=float(mixed_on_split/splitp)
                if not (np.isfinite(covariance_error) and covariance_error<2e-6 and np.isfinite(ratio)):
                    raise ValueError("split-tracer pressure covariance gate failed")
                pressure.append(dict(z=row["z"],k_h_per_Mpc=10.,cold_hot_adiabatic_speed_squared=adj[1:].tolist(),
                    assigned_single_to_separate_pressure_at_fixed_split_contrasts=ratio,
                    additive_covariance_term_per_total_density_and_cdm_delta=float(covariance)))
    return dict(dense_input_moment_weighted_L1_errors=err,moment_orders=[0,1,2,4],rows=rows,adiabatic_pressure_covariance_precaution=pressure,
        scope="Metamorphic test of Boltzmann tracer numerical representation. Split density contrasts weighted by actual native scalar component energy. Independent collisionless hierarchies at fixed metric should add; fluid closure calibrated to a joined shape need not. Neither approximate closure certifies all-scale transfer.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("joined","split","prompt"):
        p.add_argument(k,type=Path)
    p.add_argument("--eos",type=Path)
    p.add_argument("--pair",type=Path)
    p.add_argument("--joined-psd",type=Path)
    p.add_argument("--prompt-psd",type=Path)
    a=p.parse_args()
    if a.joined_psd is not None:
        result=audit(a.joined,a.split,a.prompt,a.joined_psd,a.prompt_psd,a.eos)
    else:
        result=prepare(a.eos,a.pair,a.joined,a.prompt,a.split)
    print(json.dumps(result,indent=2,allow_nan=False))
