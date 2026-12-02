"""CDF and geodesic bracket audit for the prompt + independent pair mixture."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from archived_collisionless_streaming_reference import Background
from finite_cooling_reheat_distribution_reference import TF, stream_bounds
from three_species_decay_onsager_reference import mp


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate_pair_modes(row):
    """Require the pinned pair producer's ordered coarse/fine mode metadata."""
    modes=row.get("modes")
    if not (isinstance(modes,list) and len(modes)==2):
        raise ValueError("pair history must contain exactly two ordered modes")
    for mode,(steps,bins) in zip(modes,((32,42),(64,56))):
        if not (isinstance(mode,dict) and
                type(mode.get("steps")) is int and mode["steps"]==steps and
                type(mode.get("incoming_momentum_bins")) is int and mode["incoming_momentum_bins"]==bins and
                mode.get("epoch_order")==["pre","post"]):
            raise ValueError("pair mode resolution or epoch labels do not match the producer")
        pair_vacuum_epochs(mode)


def paired_histories(a,b,esh):
    """Admit only complete, ordered producer histories with matching lineage."""
    if not (isinstance(a,dict) and isinstance(b,dict)):
        raise ValueError("prompt and pair receipts must be objects")
    if not a.get("eos_sha256")==b.get("eos_sha256")==esh:
        raise ValueError("prompt or pair EOS SHA-256 mismatch")
    reference=a.get("reference_sha256")
    if not (isinstance(reference,str) and len(reference)==64 and
            all(c in "0123456789abcdef" for c in reference) and reference==b.get("reference_sha256")):
        raise ValueError("prompt and pair reference SHA-256 missing, invalid or mismatched")
    anchor=a.get("anchor_temperature_GeV")
    if not (finite_json_number(anchor) and anchor==TF):
        raise ValueError("prompt anchor temperature does not match the shared producer TF")
    if a.get("species_order")!=["86 eV scalar","stable fermion"]:
        raise ValueError("prompt species order does not match the producer")
    prompt,pairs=a.get("cases"),b.get("episodes")
    if not (isinstance(prompt,list) and isinstance(pairs,list) and prompt and len(prompt)==len(pairs)):
        raise ValueError("prompt and pair histories must be nonempty lists of equal length")
    def identity(row):
        if not isinstance(row,dict):
            raise ValueError("history must be an object")
        values=tuple(row.get(k) for k in ("T_R_GeV","Tmax_GeV"))
        if not all(type(v) in (int,float) and 0<v<=float(np.finfo(float).max) for v in values):
            raise ValueError("history temperatures must be finite positive numbers")
        return values
    seen=set()
    for p,q in zip(prompt,pairs):
        key=identity(p)
        if key!=identity(q) or key in seen:
            raise ValueError("prompt and pair histories must match in order without duplicates")
        species=p.get("species")
        if not (isinstance(species,list) and len(species)==2 and
                all(isinstance(row,dict) for row in species)):
            raise ValueError("prompt history must contain the two ordered species objects")
        validate_pair_modes(q)
        seen.add(key)
    return zip(prompt,pairs)


def finite_json_number(value):
    """A producer JSON number, not a bool or a coercible string."""
    limit=float(np.finfo(float).max)
    return type(value) in (int,float) and -limit<=value<=limit


def numeric_vector(values):
    return isinstance(values,list) and all(finite_json_number(v) for v in values)


def numeric_matrix(values):
    return (isinstance(values,list) and bool(values) and
            all(numeric_vector(row) and len(row)==len(values[0]) for row in values))


def probe_indices(grid,cut):
    """Require an ordered probe grid and exact in-range cut membership."""
    if not numeric_vector(grid):
        raise ValueError("CDF probe grid must contain finite JSON numbers")
    grid=np.asarray(grid,dtype=float)
    if not (grid.ndim==1 and grid.size and np.all(np.isfinite(grid)) and np.all(grid[1:]>grid[:-1])):
        raise ValueError("CDF probe grid must be finite and strictly increasing")
    idx=np.searchsorted(grid,cut)
    if np.any(idx>=grid.size) or not np.array_equal(grid[idx],cut):
        raise ValueError("CDF probe grid lacks an exact requested cut")
    return idx


COUNT_CLOSURE_TOL=3e-12


def source_cdf(values,grid_size):
    """A source CDF must itself be valid, not only its weighted mixture."""
    if not numeric_vector(values):
        raise ValueError("source CDF must contain finite JSON numbers")
    v=np.asarray(values)
    if not (v.ndim==1 and v.size==grid_size and v.dtype.kind in "iuf" and
            np.all(np.isfinite(v)) and np.all(v>=0.) and np.all(v-1.<COUNT_CLOSURE_TOL) and
            np.all(v[1:]>=v[:-1])):
        raise ValueError("source CDF must match its probe grid and be finite, nondecreasing and in [0,1] within count closure tolerance")
    return v


def epoch_matrix(values,label):
    """Reject negative or nonfinite contributions before summing epochs."""
    if not numeric_matrix(values):
        raise ValueError(f"{label} must contain rectangular finite JSON numbers")
    v=np.asarray(values,dtype=float)
    if not (v.ndim==2 and v.shape[0]>0 and v.shape[1]>0 and
            np.all(np.isfinite(v)) and np.all(v>=0.)):
        raise ValueError(f"{label} must be a finite nonnegative nonempty epoch matrix")
    return v


def pair_vacuum_epochs(mode):
    """Admit the producer's pre/post by full-kernel/approximation matrix."""
    raw=mode.get("new_scalar_omega")
    if not numeric_matrix(raw):
        raise ValueError("scalar abundance epochs must contain rectangular finite JSON numbers")
    omega=np.asarray(raw,dtype=float)
    if not (omega.shape==(2,2) and np.all(np.isfinite(omega)) and np.all(omega>=0.)):
        raise ValueError("pair abundance must be a finite nonnegative two-epoch by two-channel matrix")
    return omega[:,0]


def converged_vacuum_epochs(coarse_mode,fine_mode):
    """Recheck the producer's existing relative forward gate on positive fine epochs."""
    coarse,fine=map(pair_vacuum_epochs,(coarse_mode,fine_mode))
    positive=fine>0.
    if np.any(positive):
        with np.errstate(over="ignore",divide="ignore",invalid="ignore"):
            change=np.max(np.abs(coarse[positive]/fine[positive]-1.))
        if not change<.006:
            raise ValueError("pair vacuum abundance resolution disagreement exceeds producer tolerance")
    elif np.any(coarse>0.):
        raise ValueError("zero fine vacuum abundance has no converged coarse comparison")
    # Preserve the consumer's exact zero-weight endpoint when both modes are zero.
    return fine


def recoil_edges(values):
    if not numeric_vector(values):
        raise ValueError("recoil lower edges must contain finite JSON numbers")
    v=np.asarray(values,dtype=float)
    if not (v.ndim==1 and v.size>=2 and np.all(np.isfinite(v)) and
            v[0]==0. and np.all(v[1:]>v[:-1])):
        raise ValueError("recoil lower edges must start at zero and be finite and strictly increasing")
    return np.r_[v,np.inf]


def prompt_mean_bounds(stream):
    """Apply the existing prompt producer's Jensen bracket contract before mixing."""
    if not isinstance(stream,dict):
        raise ValueError("prompt streaming receipt must be an object")
    raw=stream.get("mean_Mpc")
    whole=stream.get("global_Jensen_upper_Mpc")
    limit=float(np.finfo(float).max)
    if not (isinstance(raw,list) and len(raw)==2 and
            all(type(v) in (int,float) and 0.<=v<=limit for v in raw) and
            type(whole) in (int,float) and 0.<=whole<=limit and
            0.<=raw[0]<=raw[1]<=whole*(1+1e-12)):
        raise ValueError("prompt mean streaming bounds violate the existing Jensen ordering")
    return np.asarray(raw,dtype=float)



def validate_recoil_quantile_brackets(stream):
    """Admit the producer's three ordered finite geodesic intervals without coercion."""
    raw=stream.get("quantile_brackets_Mpc")
    limit=float(np.finfo(float).max)
    if not (isinstance(raw,list) and len(raw)==3 and
            all(isinstance(row,list) and len(row)==2 and
                all(type(v) in (int,float) and 0.<=v<=limit for v in row) and
                row[0]<=row[1] for row in raw) and
            all(a[0]<=b[0] and a[1]<=b[1] for a,b in zip(raw,raw[1:]))):
        raise ValueError("recoil quantile brackets must be three finite nonnegative ordered intervals")


def run(eos,prompt,pair):
    a,b=[json.loads(p.read_text()) for p in (prompt,pair)]
    esh=sha(eos)
    histories=paired_histories(a,b,esh)
    cut=np.array([.05,.1,.2,.5,1.,2.,4.,8.,16.])
    edges=recoil_edges(b["recoil_p_over_TF_lower_edges"])
    ia=probe_indices(a["cdf_thresholds_p_over_T"],cut)
    ib=probe_indices(b["recoil_shape_probe_thresholds"],cut)
    B=Background(eos)
    ans=[]
    for p,q in histories:
        x,y=q["modes"]
        sx,sy=[z["new_scalar_recoil_shape"] for z in (x,y)]
        S=sy
        counts=epoch_matrix(S["count_fraction_by_epoch"],"recoil count")
        moments=epoch_matrix(S["q2_weighted_count_fraction_by_epoch"],"recoil squared momentum")
        if counts.shape!=moments.shape or counts.shape[0]!=2:
            raise ValueError("recoil count and squared momentum must match the two producer epochs")
        if np.any((counts==0.) & (moments!=0.)):
            raise ValueError("zero-count recoil epoch bin has nonzero squared momentum")
        n=np.sum(counts,axis=0)
        p2=np.sum(moments,axis=0)
        if not (n.ndim==1 and p2.shape==n.shape and len(n)==len(edges)-1 and
                np.all(np.isfinite(n)) and np.all(np.isfinite(p2)) and
                np.all(n>=0.) and np.all(p2>=0.) and abs(n.sum()-1.)<COUNT_CLOSURE_TOL):
            raise ValueError("recoil count or squared momentum violates admission")
        old=p["species"][0]
        old_bounds=prompt_mean_bounds(old.get("streaming"))
        new=float(np.sum(converged_vacuum_epochs(x,y)))
        old_omega=old["Omega_h2"]
        if not finite_json_number(old_omega) or np.asarray(old_omega).dtype.kind not in "iuf":
            raise ValueError("prompt abundance must be a finite JSON number of a supported numeric dtype")
        N=old_omega+new
        if not (np.isfinite(new) and np.isfinite(N) and
                old_omega>=0. and new>=0. and N>0.):
            raise ValueError("mixture abundances must be finite, nonnegative, and have positive total")
        first=new/N
        c0=source_cdf(old["CDF_at_probes"],len(a["cdf_thresholds_p_over_T"]))[ia]
        coarse=source_cdf(sx["fraction_below_thresholds"],len(b["recoil_shape_probe_thresholds"]))
        fine=source_cdf(sy["fraction_below_thresholds"],len(b["recoil_shape_probe_thresholds"]))
        c1=fine[ib]
        maxdiff=np.max(np.abs(coarse-fine))
        if not maxdiff<.012:
            raise ValueError("pair CDF probe disagreement exceeds tolerance")
        mix=c0*(1-first)+c1*first
        if not (np.all(np.diff(mix)>=0.) and 0<=mix.min()<=mix.max()<=1.):
            raise ValueError("mixture CDF must be nondecreasing and in [0,1]")
        cf=np.cumsum(n)/n.sum()
        if np.any(np.searchsorted(cf,[.1,.5,.9],side="left")+1>=len(edges)-1):
            raise ValueError("recoil quantile bracket reaches the open final bin")
        streams=stream_bounds(B,edges,n,p2,mp,8)
        if not isinstance(streams,dict):
            raise ValueError("recoil streaming receipt must be an object")
        raw=streams.get("mean_Mpc")
        whole=streams.get("global_Jensen_upper_Mpc")
        limit=float(np.finfo(float).max)
        if not (isinstance(raw,list) and len(raw)==2 and
                all(type(v) in (int,float) and 0.<=v<=limit for v in raw) and
                type(whole) in (int,float) and 0.<=whole<=limit and
                0.<=raw[0]<=raw[1]<=whole*(1+1e-12)):
            raise ValueError("recoil mean streaming bounds violate the existing Jensen ordering")
        bounds=np.asarray(raw,dtype=float)
        validate_recoil_quantile_brackets(streams)
        bb=old_bounds*(1-first)+bounds*first
        ans.append(dict(T_R_GeV=p["T_R_GeV"],Tmax_GeV=p["Tmax_GeV"],
           conditional_mixture_scalar_Omega_h2=N,pair_fraction_of_two_component_count=first,
           cdf_thresholds_p_over_T=cut.tolist(),prompt_CDF=c0.tolist(),pair_CDF=c1.tolist(),
           first_order_mixture_CDF=mix.tolist(),pair_shape_absolute_max_CDF_probe_difference=float(maxdiff),
           standalone_pair_recoil_streaming=streams,mixture_mean_streaming_Mpc=bb.tolist()))
    return dict(eos_sha256=esh,prompt_sha256=sha(prompt),pair_sha256=sha(pair),cases=ans,
        scope="Convex combination of represented prompt and passive first-order pre-anchor pair sources, no further reactions. These are conditional geodesic statistics, not perturbative power or coupled physical yields.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("eos","prompt","pair"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.eos,a.prompt,a.pair),indent=2,allow_nan=False))
