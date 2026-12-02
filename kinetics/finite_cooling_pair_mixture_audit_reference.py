"""CDF and geodesic bracket audit for the prompt + independent pair mixture."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from archived_collisionless_streaming_reference import Background
from finite_cooling_reheat_distribution_reference import stream_bounds
from three_species_decay_onsager_reference import mp


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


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
        seen.add(key)
    return zip(prompt,pairs)


def probe_indices(grid,cut):
    """Require an ordered probe grid and exact in-range cut membership."""
    grid=np.asarray(grid,dtype=float)
    if not (grid.ndim==1 and grid.size and np.all(np.isfinite(grid)) and np.all(grid[1:]>grid[:-1])):
        raise ValueError("CDF probe grid must be finite and strictly increasing")
    idx=np.searchsorted(grid,cut)
    if np.any(idx>=grid.size) or not np.array_equal(grid[idx],cut):
        raise ValueError("CDF probe grid lacks an exact requested cut")
    return idx


def run(eos,prompt,pair):
    a,b=[json.loads(p.read_text()) for p in (prompt,pair)]
    esh=sha(eos)
    histories=paired_histories(a,b,esh)
    cut=np.array([.05,.1,.2,.5,1.,2.,4.,8.,16.])
    edges=np.r_[b["recoil_p_over_TF_lower_edges"],np.inf]
    ia=probe_indices(a["cdf_thresholds_p_over_T"],cut)
    ib=probe_indices(b["recoil_shape_probe_thresholds"],cut)
    B=Background(eos)
    ans=[]
    for p,q in histories:
        x,y=q["modes"]
        sx,sy=[z["new_scalar_recoil_shape"] for z in (x,y)]
        S=sy
        n=np.sum(S["count_fraction_by_epoch"],axis=0)
        p2=np.sum(S["q2_weighted_count_fraction_by_epoch"],axis=0)
        if not (n.ndim==1 and p2.shape==n.shape and len(n)==len(edges)-1 and
                np.all(np.isfinite(n)) and np.all(np.isfinite(p2)) and
                np.all(n>=0.) and np.all(p2>=0.) and abs(n.sum()-1.)<3e-12):
            raise ValueError("recoil count or squared momentum violates admission")
        old=p["species"][0]
        new=float(np.sum(np.array(y["new_scalar_omega"])[:,0]))
        N=old["Omega_h2"]+new
        if not (np.isfinite(old["Omega_h2"]) and np.isfinite(new) and np.isfinite(N) and
                old["Omega_h2"]>=0. and new>=0. and N>0.):
            raise ValueError("mixture abundances must be finite, nonnegative, and have positive total")
        first=new/N
        c0=np.asarray(old["CDF_at_probes"])[ia]
        c1=np.asarray(S["fraction_below_thresholds"])[ib]
        maxdiff=np.max(np.abs(np.array(sx["fraction_below_thresholds"])-np.array(sy["fraction_below_thresholds"])))
        if not maxdiff<.012:
            raise ValueError("pair CDF probe disagreement exceeds tolerance")
        mix=c0*(1-first)+c1*first
        if not (np.all(np.diff(mix)>=0.) and 0<=mix.min()<=mix.max()<=1.):
            raise ValueError("mixture CDF must be nondecreasing and in [0,1]")
        streams=stream_bounds(B,edges,n,p2,mp,8)
        bb=np.asarray(old["streaming"]["mean_Mpc"])*(1-first)+np.asarray(streams["mean_Mpc"])*first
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
