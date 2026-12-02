"""Native scalar-tracer configurations at the fixed-count benchmark abundances."""
import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np

from archived_class_scalar_tracer_reference import extract
from archived_collisionless_streaming_reference import Background
from class_exact_coordinate_remap_reference import scan


def unique_manifest_keys(pairs):
    result={}
    for key,value in pairs:
        if key in result:
            raise ValueError(f"duplicate finite-cooling manifest key: {key}")
        result[key]=value
    return result


def prepare(psd,manifest,out):
    source=json.loads(manifest.read_text(),object_pairs_hook=unique_manifest_keys)
    # The producer contract has two histories and two exact smoothing widths.
    # Preflight identity before scanning or writing any of the requested subset.
    if not isinstance(source,dict) or not isinstance(source.get("components"),list):
        raise ValueError("finite-cooling manifest requires component rows")
    if ("pairs_sha256" in source)!=("prompt_sha256" in source):
        raise ValueError("incomplete pair-mixture manifest markers")
    # Source digest strings are provenance metadata, not authenticated inputs.
    # Keep minimal legacy manifests valid; validate each digest when present.
    for field in ("eos_sha256","distribution_sha256","prompt_sha256","pairs_sha256"):
        if field in source and (not isinstance(source[field],str) or
                                re.fullmatch(r"[0-9a-fA-F]{64}",source[field]) is None):
            raise ValueError(f"invalid finite-cooling manifest source digest: {field}")
    pairmix=("pairs_sha256" in source and "prompt_sha256" in source)
    scalar_rows=[]
    identities=set()
    for a in source["components"]:
        if not isinstance(a,dict) or "species" not in a:
            raise ValueError("invalid finite-cooling manifest component")
        if a["species"]!="scalar":
            continue
        key,sigma=a.get("case"),a.get("sigma_ln_q")
        if (key not in ("instant","ratio5") or type(sigma) not in (int,float)
                or sigma not in (.10,.14)):
            raise ValueError("unsupported finite-cooling scalar history or smoothing width")
        if (key,sigma) in identities:
            raise ValueError("duplicate finite-cooling scalar history/width")
        identities.add((key,sigma))
        scalar_rows.append(a)
    if not scalar_rows:
        raise ValueError("finite-cooling manifest requires at least one scalar component")
    # Both native exporters emit this marker; minimal legacy test manifests
    # intentionally do not. This checks internal metadata, not authenticity.
    native="q_from_p_over_T" in source
    native_abundances={}
    if native:
        q_factor=source["q_from_p_over_T"]
        if not (type(q_factor) in (int,float) and 0<q_factor<float("inf")):
            raise ValueError("invalid native finite-cooling momentum scale")
        for a in scalar_rows:
            key,sigma=a["case"],a["sigma_ln_q"]
            suffix="-pair-mix" if pairmix else ""
            expected=f"{key}-scalar{suffix}-sigma{sigma:.2f}.dat"
            if a.get("file")!=expected:
                raise ValueError("native scalar PSD filename does not match row identity")
            abundance=a.get("actual_fixed_count_Omega_h2")
            if not (type(abundance) in (int,float) and 0<abundance<(4e-9 if pairmix else 2.4e-9)):
                raise ValueError("invalid native scalar abundance")
            if key in native_abundances and native_abundances[key]!=abundance:
                raise ValueError("native smoothing controls disagree on fixed count")
            native_abundances[key]=abundance
            if pairmix:
                parts=(a.get("prompt_omega_h2"),a.get("first_order_pair_omega_h2"))
                if not (all(type(v) in (int,float) and 0<=v<=abundance for v in parts)
                        and sum(parts)==abundance):
                    raise ValueError("native pair-mixture abundance disagrees with components")
            else:
                mass=a.get("mass_eV")
                if not (type(mass) in (int,float) and mass==86):
                    raise ValueError("native scalar mass does not match tracer mass")
    prepared=[]
    for a in scalar_rows:
        key,sigma=a["case"],a["sigma_ln_q"]
        p=psd/a["file"]
        if hashlib.sha256(p.read_bytes()).hexdigest()!=a["sha256"]:
            raise ValueError(f"input PSD SHA-256 mismatch: {p}")
        n=160 if sigma==.10 else 224
        if pairmix:
            for n in (n,320,448):
                g=scan(p,n)["best"]
                if g["maximum_residual"]<1e-6:
                    break
        else:
            rank=scan(p,n)
            g=rank["at_native_scale_1"] if key=="instant" else rank["best"]
        if not g["maximum_residual"]<1e-6:
            raise ValueError(f"external moment gate failed: {(key,sigma,n,g)}")
        scale=g["scale"]
        prefix="finite_cooling_pairmix_tracer" if pairmix else "finite_cooling_tracer"
        name=f"{prefix}_{key}_s{round(sigma*100)}_sync"
        dst=out/(name+".dat")
        dat=np.loadtxt(p)
        dat[:,0]/=scale
        abundance=a["actual_fixed_count_Omega_h2"]
        if not 0<abundance<(4e-9 if pairmix else 2.4e-9):
            raise ValueError(f"fixed-count abundance outside benchmark domain: {abundance}")
        ini=f"""output = mPk,dTk
P_k_max_h/Mpc = 10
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
k_per_decade_for_pk = 14
tol_perturbations_integration = 1e-07
root = {out}/{name}_
omega_cdm = 0.12
N_ncdm = 1
m_ncdm = 86
T_ncdm = {scale}
deg_ncdm = 1
use_ncdm_psd_files = 1
ncdm_psd_filenames = {dst}
tol_ncdm = 1e-05
tol_ncdm_bg = 1e-07
omega_ncdm = {abundance}
ncdm_quadrature_strategy = 2
ncdm_maximum_q = 20
ncdm_N_momentum_bins = {n}
ncdm_fluid_trigger_tau_over_tau_k = 20
l_max_ncdm = 14
k_min_tau0 = 100
"""
        prepared.append((dst,dat,out/(name+".ini"),ini,dict(
            name=name,case=key,sigma=sigma,native_momentum_nodes=n,
            input_sha256=a["sha256"],remap_sha256=None,
            momentum_scale=scale,fixed_omega_h2=abundance,external_moment_gate=g)))
    # Finish the existing numerical and input-integrity gates before writing.
    # This is not an I/O transaction or a concurrency guarantee.
    out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for dst,dat,ini_path,ini,row in prepared:
        np.savetxt(dst,dat,fmt="%.16e")
        ini_path.write_text(ini)
        row["remap_sha256"]=hashlib.sha256(dst.read_bytes()).hexdigest()
        rows.append(row)
    return dict(cases=rows,**({"first_order_pair_mixture":True} if pairmix else {}),scope="Adiabatic collisionless scalar tracer after 1 MeV. The dominant 20 MeV species is replaced by a cold component, not evolved jointly; reconstructed smoothing and external quadrature checks do not certify perturbations.")


def compare(out,eos,cases):
    # This wrapper compares the two histories and two smoothing controls
    # emitted by the finite-cooling exporters, in one mixture mode at a time.
    # A nonempty subset is permitted; names alone do not authenticate payloads.
    cases=list(cases)
    case_modes={f"finite_cooling{mode}_tracer_{tag}_s{width}_sync":mode
                for mode in ("","_pairmix") for tag in ("instant","ratio5")
                for width in (10,14)}
    if not cases or any(not isinstance(c,str) or c not in case_modes for c in cases):
        raise ValueError("unknown finite-cooling tracer case; use exporter case names")
    if len(set(cases))!=len(cases):
        raise ValueError("duplicate finite-cooling tracer control")
    if len({case_modes[c] for c in cases})!=1:
        raise ValueError("cannot compare prompt-only and pair-mixture controls together")
    ai=float(Background(eos).scale(.001))
    v=extract(out,cases,ai)
    for r in v["anchor_diagnostics"]:
        line=(out/(r["case"]+".ini")).read_text()
        a=float(re.search(r"(?m)^omega_ncdm = ([^\n]+)$",line)[1])
        e=abs(r["present_NATIVE_energy_density_omega_h2"]/a-1.)
        if not e<2e-9:
            raise ValueError(f"{r['case']}: native density gate failed: {e}")
        if not r["largest_mode_k_times_tau_at_archive"]<.001:
            raise ValueError(f"{r['case']}: archive horizon gate failed: {r['largest_mode_k_times_tau_at_archive']}")
        r["target_fixed_count_scalar_omega_h2"]=a
        r["relative_native_density_defect"]=e
    for row in v["rows"]:
        rows=[]
        for tag in ("instant","ratio5"):
            picks=[c for c in row["cases"] if ("_"+tag+"_") in c["case"]]
            if not picks:
                continue
            lo,hi=max(c["native_k_h_per_Mpc"][0] for c in picks),min(c["native_k_h_per_Mpc"][-1] for c in picks)
            if not (lo<.015 and hi>10.):
                raise ValueError(f"{tag}: insufficient common transfer range: {(lo,hi)}")
            from scipy.interpolate import PchipInterpolator
            grid=np.geomspace(.015,10.,201)
            q=np.array([PchipInterpolator(np.log(c["native_k_h_per_Mpc"]),
                                c["native_delta_scalar_over_delta_cdm"])(np.log(grid)) for c in picks])
            e=float(np.max(np.ptp(q,axis=0)))
            if len(picks)==2:
                if not e<.016:
                    raise ValueError(f"{tag}: two-control spread gate failed: {e}")
            rows.append(dict(history=tag,smoothing_control_count=len(picks),max_spread_between_shape_and_momentum_grid_controls=e,
                    common_test_range_h_per_Mpc=[.015,10.],minimum_amplitude_on_control_grid=float(q.min())))
        row["per_history_control_comparison"]=rows
        del row["probe_max_variant_spread"]
        for c in row["cases"]:
            c["native_k_max_h_per_Mpc"]=c["native_k_h_per_Mpc"][-1]
            del c["native_k_h_per_Mpc"],c["native_delta_scalar_over_delta_cdm"]
    pairmix=any("pairmix" in c for c in cases)
    mode="first-order prompt plus pre-anchor spontaneous pair count" if pairmix else "actual prompt-only scalar density"
    v["scope"]=f"Adiabatic collisionless scalar tracer: scalar contrast relative to CDM in the same run, cold approximation for dominant stable matter, {mode}. Not total-matter suppression, pre-1MeV perturbations, a dominant scalar transfer, or an observational constraint."
    return v


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("--psd",type=Path)
    p.add_argument("--manifest",type=Path)
    p.add_argument("--eos",type=Path)
    p.add_argument("--compare",nargs="+")
    a=p.parse_args()
    if a.compare:
        assert a.eos is not None
        result=compare(a.out.resolve(),a.eos,a.compare)
    else:
        assert a.psd is not None and a.manifest is not None
        result=prepare(a.psd.resolve(),a.manifest,a.out.resolve())
    print(json.dumps(result,indent=2,allow_nan=False))
