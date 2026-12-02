"""Pressure-preserving log-q smoothing control for archived CLASS inputs."""
import argparse
import hashlib
import json
import math
import tempfile
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.ndimage import gaussian_filter1d

from archived_class_manual_momentum_gate_reference import audit


def stable_manifest_density(export, psd):
    """Check the stable row against the pinned two-component PSD exporter."""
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

    manifest = json.loads((export/"manifest.json").read_text(), object_pairs_hook=unique_keys)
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
    table = np.loadtxt(psd, ndmin=2)
    if (table.shape[0] < 2 or table.shape[1] != 2 or
            not np.all(np.isfinite(table)) or np.any(table <= 0.) or
            np.any(np.diff(table[:,0]) <= 0.)):
        raise ValueError("stable PSD requires finite positive rows on an increasing grid")
    q, f = table.T
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        table_count = 4. * math.pi * float(np.trapezoid(q*q*f,q))
    # Same relative serialization check as the scalar tracer, not an
    # independent proof of absolute conversion or same-run provenance.
    if (not math.isfinite(table_count) or table_count <= 0. or
            not math.isclose(table_count, counts[0], rel_tol=1e-12, abs_tol=0.) or
            not math.isclose(factors[0], factors[1], rel_tol=1e-12, abs_tol=0.)):
        raise ValueError("manifest count/density or stable PSD number mismatch")
    return densities[0]


def smoothing(path, output, sigma=.055):
    path, output = Path(path), Path(output)
    if (path.resolve() == output.resolve() or output.is_symlink() or
            (output.exists() and path.samefile(output))):
        raise ValueError("smoothing requires a distinct, non-symlink output")
    table = np.loadtxt(path, ndmin=2)
    if (table.shape[0] < 2 or table.shape[1] != 2 or
            not np.all(np.isfinite(table)) or np.any(table <= 0.)):
        raise ValueError("smoothing requires finite positive q and PSD in two columns")
    if not np.isfinite(sigma) or sigma <= 0.:
        raise ValueError("smoothing requires finite positive sigma")
    q, f = table.T
    x = np.log(q)
    d = np.diff(x)
    if not (d.min() > 0 and np.ptp(d) < 1e-12):
        raise ValueError("smoothing requires the existing uniform log-q grid")
    if not np.isfinite(sigma/d[0]):
        raise ValueError("smoothing requires finite filter width in grid units")
    measure = q**3 * f
    norm = np.trapezoid(f*q*q,q)
    if not np.isfinite(norm) or norm <= 0. or not np.all(np.isfinite(measure)):
        raise ValueError("smoothing requires finite positive input normalization")
    m = np.array([np.trapezoid(q**(2+j) * f, q) / norm for j in range(1,5)])
    if not np.all(np.isfinite(m)) or np.any(m <= 0.):
        raise ValueError("smoothing requires finite positive input moments")
    # A Gaussian log shift multiplies <q^j> by exp(j^2*sigma^2/2).
    # The compensating shift preserves the q^2 pressure moment.
    g = q * np.exp(-sigma**2)
    if not np.all(np.isfinite(g)) or np.any(g <= 0.) or np.any(np.diff(g) <= 0.):
        raise ValueError("smoothing requires finite positive increasing output grid")
    h = gaussian_filter1d(measure, sigma/d[0], mode="constant", truncate=10.) / g**3
    h += h.max() * 1e-18 * np.exp(-g/8)
    raw_norm = np.trapezoid(h*g*g,g)
    if not np.isfinite(raw_norm) or raw_norm <= 0.:
        raise ValueError("smoothing requires finite positive output normalization")
    h *= norm / raw_norm
    if not np.all(np.isfinite(h)) or np.any(h <= 0.):
        raise ValueError("smoothing requires finite positive output PSD")
    values = CubicSpline(g,h)((g[:-1,None]*np.array([.2,.5,.8])
                              +g[1:,None]*np.array([.8,.5,.2])).ravel())
    if not np.all(np.isfinite(values)) or not (np.min(values) > 0 and h[-1] < h[-2]):
        raise ValueError("smoothing failed the existing spline sample or tail gate")
    moments = np.array([np.trapezoid(g**(2+j)*h,g)/norm for j in range(1,5)])
    ratio = moments/m
    if (not np.all(np.isfinite(ratio)) or np.any(ratio <= 0.) or
            not abs(ratio[1]-1.) < 6e-6):
        raise ValueError("smoothing failed the existing pressure-moment gate")
    spec = [64,96,128,160,256]
    # Homogeneous moments use q_i^2 times f0, epsilon=sqrt(q^2+(am/T0)^2).
    # This is a tabulated-shape check, not a Friedmann or production run.
    T0_eV=8.617333262e-5*2.72548
    a=np.geomspace(1e-13,1.,90)
    def ratios(nodes, distribution):
        am=a[:,None]*2e7/T0_eV
        eps=np.hypot(nodes,am)
        wt=nodes**2*distribution
        return np.column_stack([np.trapezoid(eps*wt,nodes,axis=1),
                                np.trapezoid(wt*nodes**2/(3*eps),nodes,axis=1)])
    after, before = ratios(g,h), ratios(q,f)
    if (not np.all(np.isfinite(after)) or not np.all(np.isfinite(before)) or
            np.any(after <= 0.) or np.any(before <= 0.)):
        raise ValueError("smoothing requires finite positive background moments")
    comparison=after/before-1.
    if not np.all(np.isfinite(comparison)):
        raise ValueError("smoothing requires finite background drifts")
    output_norm = np.trapezoid(g**2*h,g)
    if not np.isfinite(output_norm) or output_norm <= 0. or not np.isfinite(norm/output_norm):
        raise ValueError("smoothing requires finite positive output normalization ratio")
    background=[dict(scale_factor=float(a[j]),relative_drift=dict(density=float(v[0]),pressure=float(v[1])))
                for j,v in enumerate(comparison)]
    # Audit the exact serialized PSD before replacing the destination.
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".pressure-smoothing-") as tmp:
        staged = Path(tmp) / output.name
        np.savetxt(staged,np.c_[g,h],fmt="%.16e")
        result = dict(sigma_log_q=sigma,
                    input_and_output_sha256=[hashlib.sha256(Path(z).read_bytes()).hexdigest()
                                             for z in (path,staged)],
                    raw_over_output_number=float(norm/output_norm),
                    q_moments_after_over_before=ratio.tolist(),
                    maximum_background_density_and_pressure_drift=np.max(np.abs(comparison),axis=0).tolist(),
                    background_moment_drift=background,
                    raw_manual=audit(path,spec,20.)["results"],
                    smoothed_manual=audit(staged,spec,20.)["results"])
        json.dumps(result, allow_nan=False)
        staged.replace(output)
    return result



def config(out,name,dark_density,psd=None,n=None,high_sampling=False,trigger=8,qmax=20.,*,destination=None):
    anchor=1e-8
    conf=f"""output = mPk
P_k_max_h/Mpc = 3
z_pk = 0,5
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
perturbations_verbose = {3 if psd else 1}
write background = yes
headers = yes
k_per_decade_for_pk = {45 if high_sampling else 18}
tol_perturbations_integration = 1e-7
root = {out}/{name}_
"""
    if not high_sampling:
        conf += "k_min_tau0 = 100\n"
    if psd is None:
        conf += f"omega_cdm = {dark_density+anchor}\n"
    else:
        conf+=f"""omega_cdm = {anchor}
N_ncdm = 1
m_ncdm = 20000000
T_ncdm = 1
deg_ncdm = 1
use_ncdm_psd_files = 1
ncdm_psd_filenames = {psd}
tol_ncdm = 1e-5
tol_ncdm_bg = 1e-7
omega_ncdm = {dark_density:.17g}
ncdm_quadrature_strategy = 3
ncdm_maximum_q = {qmax:.17g}
ncdm_N_momentum_bins = {n}
ncdm_fluid_trigger_tau_over_tau_k = {trigger}
l_max_ncdm = 8
"""
    # Keep final solver paths in the text even when staging the file.
    ((out if destination is None else destination)/(name+".ini")).write_text(conf)


def read(out, case, redshift_index):
    table = np.loadtxt(out/f"{case}_00_z{redshift_index}_pk.dat")
    assert table.shape[1] == 2 and np.all(table > 0)
    assert np.all(np.diff(table[:,0]) > 0.)
    return table


def at(table,k):
    assert table[0,0] <= np.min(k) <= np.max(k) <= table[-1,0]
    return np.exp(PchipInterpolator(np.log(table[:,0]),np.log(table[:,1]))(np.log(k)))


def _positive_power_ratio(numerator, denominator):
    with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
        ratio = numerator / denominator
    if not np.all(np.isfinite(ratio)) or not np.all(ratio > 0.):
        raise ValueError("CLASS power ratio must be finite and strictly positive")
    return ratio


def spectrum(out,others):
    rows=[]
    for i,z in enumerate((0,5),1):
        cd=read(out,"cdm_balanced_grid_sync",i)
        rr=read(out,"cdm_true_sync",i)
        b=read(out,"psd_balanced_sync",i)
        mask=(cd[:,0]>=.012)&(cd[:,0]<=2.9)
        k,P=cd[mask].T
        if not (len(k)>20 and b.shape==cd.shape):
            raise ValueError("CLASS matched-grid comparison requires more than 20 reference modes and equal table shapes")
        PB=at(b,k)
        delta0=np.max(np.abs(_positive_power_ratio(b[:,0],cd[:,0])-1.))
        shift=np.max(np.abs(_positive_power_ratio(PB,b[mask,1])-1.))
        if not (delta0<1e-6 and shift<1e-5):
            raise ValueError("CLASS matched-grid comparison failed the existing node-shift or self-interpolation gate")
        balanced=_positive_power_ratio(PB,P)
        alternative=_positive_power_ratio(at(rr,k),P)
        trial={c:_positive_power_ratio(at(read(out,c,i),k),P) for c in others}
        rows.append(dict(z=z,mode_count=len(k),k_bounds_h_per_Mpc=[k[0],k[-1]],
                         max_relative_native_node_shift=float(delta0),
                         max_smooth_self_interpolation_effect=float(shift),
                         max_CDM_grid_interpolation_plus_solver_difference=float(np.max(np.abs(alternative-1.))),
                         archived_ratio_curve_on_reference_nodes=dict(k_h_per_Mpc=k.tolist(),
                             balanced_over_CDM=balanced.tolist(),
                             alternative_CDM_over_CDM=alternative.tolist(),
                             other_cases_over_CDM={c:v.tolist() for c,v in trial.items()}),
                         max_pressure_balanced_P_over_matched_CDM_minus_one=float(np.max(np.abs(balanced-1.))),
                         control_cases={c:dict(max_P_over_matched_CDM_minus_one=float(np.max(np.abs(v-1.))),
                                               max_pressure_balanced_minus_case_over_CDM=float(np.max(np.abs(balanced-v))))
                                        for c,v in trial.items()}))
    return rows


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("--fine-export",type=Path)
    p.add_argument("--standard-export",type=Path)
    p.add_argument("--audit",type=Path)
    p.add_argument("--compare",nargs="+")
    a=p.parse_args()
    a.out=a.out.resolve()
    a.out.mkdir(parents=True,exist_ok=True)
    if a.compare is not None:
        print(json.dumps(dict(rows=spectrum(a.out,a.compare)),indent=2,allow_nan=False))
    else:
        if a.fine_export is None or a.standard_export is None or a.audit is None:
            raise ValueError("generation requires both exports and an audit destination")
        raw=(a.fine_export/"stable.dat").resolve()
        ref=(a.standard_export/"stable.dat").resolve()
        om=stable_manifest_density(a.fine_export,raw)
        om0=stable_manifest_density(a.standard_export,ref)
        ratio=om/om0
        if not math.isfinite(ratio) or not abs(ratio-1.)<2e-6:
            raise ValueError("CLASS stable densities failed the existing export agreement gate")
        conf=(("cdm_balanced_grid_sync",om,None,None,False,8),
              ("cdm_true_sync",om,None,None,True,8),
              ("psd_balanced_sync",om,a.out/"balanced-0.055.dat",256,False,8),
              ("psd_true_sync_base",om,ref,64,True,4),
              ("psd_true_sync_fine",om,raw,128,True,8),
              ("psd_raw64_matched_sync",om,raw,64,False,8),
              ("psd_raw256_matched_sync",om,raw,256,False,8),
              ("psd_raw128_matched_sync",om,raw,128,False,8),
              ("psd_raw128_q2137_matched_sync",om,raw,128,False,8,21.370224719101124))
        # Preflight all published paths; do not replace exported input files or
        # publish a receipt at one of the generated data/config destinations.
        destinations=[a.out/"balanced-0.055.dat"]+[a.out/(args[0]+".ini") for args in conf]+[a.audit]
        sources=[root/name for root in (a.fine_export,a.standard_export)
                 for name in ("stable.dat","scalar.dat","manifest.json")]
        if any(p.is_symlink() or (p.exists() and not p.is_file()) or not p.parent.is_dir()
               for p in destinations):
            raise ValueError("generation requires regular, non-symlink output paths with existing parents")
        resolved=[p.resolve() for p in destinations]
        if (len(set(resolved)) != len(resolved) or
                set(resolved).intersection(p.resolve() for p in sources)):
            raise ValueError("generation requires distinct output paths separate from exports")
        existing_sources=[p for p in sources if p.exists()]
        existing_destinations=[p for p in destinations if p.exists()]
        for i,p in enumerate(existing_destinations):
            if any(p.samefile(q) for q in existing_sources+existing_destinations[:i]):
                raise ValueError("generation output aliases an export or another output")

        # All numerical checks, config writes and strict receipt serialization
        # precede the first replacement. This is not a multi-file transaction:
        # a filesystem failure during final replacement may still publish a subset.
        with tempfile.TemporaryDirectory(dir=a.out,prefix=".pressure-generation-") as tmp, \
                tempfile.TemporaryDirectory(dir=a.audit.parent,prefix=".pressure-receipt-") as receipt_tmp:
            staged=Path(tmp)
            staged_receipt=Path(receipt_tmp)/a.audit.name
            result=smoothing(raw,staged/"balanced-0.055.dat")
            result["qmax_phase_controls"]=[audit(raw,[128],q) for q in (20.,21.370224719101124)]
            for args in conf: config(a.out,*args,destination=staged)
            staged_receipt.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
            for target in destinations[:-1]:
                (staged/target.name).replace(target)
            staged_receipt.replace(a.audit)
