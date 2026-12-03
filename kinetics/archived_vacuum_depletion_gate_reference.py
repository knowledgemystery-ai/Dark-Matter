"""Optimistic vacuum-only depletion after actual retained-count checkpoints."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from conditional_relic_normalization_reference import conversion
from late_radiation_background_reference import TabulatedRadiation
from sm_dark_entropy_exchange_reference import C, MPL
from three_species_decay_onsager_reference import M, m, mp, y


def archived_cap(snapshot,minimum_energy):
    p=np.asarray(snapshot["lab_momentum_edges_GeV"])
    if (p.ndim!=1 or p.size<2 or p.dtype.kind not in "iuf"
            or not np.all(np.isfinite(p)) or np.any(p<0) or np.any(p[1:]<=p[:-1])):
        raise ValueError("archive cap requires finite nonnegative strictly increasing momentum edges")
    th=np.asarray(snapshot["entropy_variable_scalar"])
    if th.shape!=(2,p.size-1) or th.dtype.kind not in "iuf" or not np.all(np.isfinite(th)):
        raise ValueError("archive cap requires two finite real entropy coefficients per cell")
    threshold=np.asarray(minimum_energy)
    if (threshold.ndim!=0 or threshold.dtype.kind not in "iuf"
            or not np.isfinite(threshold) or threshold<0):
        raise ValueError("archive cap requires a finite nonnegative real energy threshold")
    if p.dtype.kind in "iu":
        p=p.astype(float)
    if th.dtype.kind in "iu":
        th=th.astype(float)
    with np.errstate(over="ignore",invalid="ignore",divide="ignore"):
        kinetic=p*p/(np.hypot(p,mp)+mp)
        dk=np.diff(kinetic)
    if not np.all(np.isfinite(kinetic)) or not np.all(np.isfinite(dk)) or np.any(dk<=0):
        raise ValueError("archive cap requires finite positive represented kinetic widths")
    a,b=th
    low=np.maximum(minimum_energy-mp,kinetic[:-1])
    use=low<kinetic[1:]
    if not np.any(use):
        return 0.
    # Entropy exponent is affine in kinetic energy on each cell.
    with np.errstate(over="ignore",invalid="ignore",divide="ignore"):
        z=a[use]+b[use]*np.clip((low[use]-kinetic[:-1][use])/dk[use],0.,1.)
        right=a[use]+b[use]
    if not np.all(np.isfinite(z)) or not np.all(np.isfinite(right)):
        raise ValueError("archive cap requires finite entropy coordinates on selected cells")
    zmin=float(np.minimum(z,right).min())
    if not np.isfinite(zmin) or zmin<=0.:
        raise ValueError("archive cap requires a positive finite minimum Bose coordinate")
    with np.errstate(over="ignore",invalid="ignore",divide="ignore"):
        cap=float(np.exp(-zmin)/(-np.expm1(-zmin)))
    if not np.isfinite(cap):
        raise ValueError("archive cap requires finite represented occupation")
    return cap


def _positive_scalar(value, name):
    a=np.asarray(value)
    if a.ndim!=0 or a.dtype.kind not in "iuf" or not np.isfinite(a) or a<=0:
        raise ValueError(f"{name} must be a finite positive real scalar")
    return value


def comparison(radiation, normalization, shapes, target=.120):
    target=_positive_scalar(target,"benchmark target")
    data=np.loadtxt(radiation,ndmin=2)
    if data.ndim!=2 or data.shape[1]!=3 or len(data)<3 or not np.all(np.isfinite(data)):
        raise ValueError("radiation table requires at least three finite three-column rows")
    t,gs,gr=data.T
    if np.any(t[1:]<=t[:-1]) or np.any(gs<=0) or np.any(gr<=0):
        raise ValueError("radiation table requires increasing temperatures and positive degrees of freedom")
    # Upper across 0 <= T <= 50 MeV, including the T=0 endpoint. PCHIP
    # of log(g_s) has no overshoot between knots. Extend by constant g_s
    # below the first positive table knot; its value equals the T=0 row.
    if t[0]!=0. or gs[0]!=gs[1]:
        raise ValueError("radiation table requires a zero endpoint with matching entropy degrees")
    retained=t[(t>0.)&(t<=1.1)]
    if len(retained)<2 or not retained[0]<.05<retained[-1]:
        raise ValueError("radiation table does not bracket the 50 MeV reference")
    fac=_positive_scalar(conversion(radiation)["Omega_h2_per_GeV_times_yield"],"relic conversion")
    table=TabulatedRadiation(radiation,.05)
    if not table.lo<table.initial<table.sg.x[-1]:
        raise ValueError("radiation table does not bracket the 50 MeV reference")
    x,w=roots_legendre(12)
    K=y**4/(8*np.pi*M*M)
    a_gamma=np.sqrt(2*C/3)/MPL
    out=[]
    for row,path in zip(normalization,shapes,strict=True):
        snap=json.loads(Path(path).read_text())["snapshots"][-1]
        end=_positive_scalar(row["final_visible_temperature_GeV"],"normalization temperature")
        snap_end=_positive_scalar(snap["T_visible_GeV"],"snapshot temperature")
        if not abs(snap_end/end-1.)<1e-8:
            raise ValueError("snapshot and normalization temperatures disagree")
        if not table.lo<=np.log(end)<=table.initial:
            raise ValueError("checkpoint temperature outside represented comparison domain")
        gmax=float(gs[:np.searchsorted(t,end,side="right")+1].max())
        # Total stable particle+antiparticle Y, for a charge-symmetric gas.
        Y=_positive_scalar(row["yield_per_retained_species"][1],"stable yield")
        omega=_positive_scalar(row["conditional_Omega_h2"][1],"stable normalization Omega")
        initial=_positive_scalar(fac*m*Y,"fixed-count Omega")
        if not abs(initial/omega-1.)<2e-14:
            raise ValueError("stable yield and normalization Omega disagree")
        optical_upper=K*Y/2*(4*C/3)*gmax*end/a_gamma
        # Sharper control uses a radiation-only H, still deliberately
        # dropping matter and all post-checkpoint additional injection.
        upper=np.log(end)
        lower=table.lo
        edges=np.unique(np.r_[lower,np.clip(table.sg.x,lower,upper),upper])
        integ=0.
        for l,r in zip(edges,edges[1:]):
            u=(l+r)/2+(r-l)/2*x
            H=np.sqrt(C/3)*np.exp(2*u+table.rg(u)/2)/MPL
            s=4*C/3*np.exp(3*u+table.sg(u))
            slope=3+table.sg.derivative()(u)
            # A positive integrated optical depth cannot certify the sign of
            # each sampled entropy-clock contribution. Reject, do not clip.
            if not np.all(np.isfinite(slope)) or np.any(slope<0.):
                raise ValueError("sampled log-entropy slope must be finite and nonnegative")
            integ+=(r-l)/2*np.sum(w*s/H*slope/3)
        g_r=float(np.exp(table.rg(lower)))
        integ+=(4*C/3)*gs[1]*np.exp(lower)/(np.sqrt(C*g_r/3)/MPL)
        optical_rad=K*Y/2*integ
        if not (np.isfinite(optical_upper) and np.isfinite(optical_rad)
                and 0.<optical_rad<optical_upper):
            raise ValueError("radiation optical depth failed the existing ordered positive bound")
        if not initial/(1+optical_upper)>target:
            raise ValueError("photon-only lower bound does not exceed target")
        pmax=snap["lab_momentum_edges_GeV"][-1]
        # Each final scalar lies above this energy on the initial retained
        # incoming support; one of the two necessarily has E >= m.
        max_Etot=2*np.hypot(m,pmax)
        Emin=m*m/max_Etot
        F=archived_cap(snap,Emin)
        Fhard=archived_cap(snap,m)
        if not 0.<=Fhard<=F:
            raise ValueError("hard occupation cap exceeds full occupation cap")
        result=dict(final_visible_temperature_GeV=end, stable_fixed_count_Omega_h2=initial,
            upper_optical_depth_photon_only=optical_upper, radiation_table_optical_depth=optical_rad,
            lower_Omega_h2_photon_bound=initial/(1+optical_upper),
            lower_Omega_h2_radiation_table=initial/(1+optical_rad),
            necessary_final_F_if_stimulation_is_uniformly_bounded_photon_only=max(0.,np.sqrt((initial/target-1.)/optical_upper)-1.),
            necessary_final_F_if_stimulation_is_uniformly_bounded_radiation_table=max(0.,np.sqrt((initial/target-1.)/optical_rad)-1.),
            retained_fermion_max_lab_momentum_GeV=pmax,
            archived_scalar_occupation_cap_on_retained_initial_final_support=F,
            archived_hard_scalar_occupation_cap_on_retained_initial_final_support=Fhard,
            archived_max_Bose_multiplier_retained_initial_with_vacuum_exterior=(1+F)*(1+Fhard),
            conservative_scalar_min_lab_energy_GeV=Emin,
            corresponding_scalar_min_lab_momentum_GeV=np.sqrt((Emin-mp)*(Emin+mp)))
        if not np.all(np.isfinite(list(result.values()))):
            raise ValueError("nonfinite represented comparison result")
        out.append(result)
    if not out or not min(r["lower_Omega_h2_photon_bound"] for r in out)>target:
        raise ValueError("comparison requires a nonempty archive set with photon bounds above target")
    return dict(vacuum_sigma_v_upper_GeV_minus2=K, benchmark_target=target, rows=out,
        scope="Symmetric retained stable archive counts, adiabatic visible entropy and expanding radiation floor; only vacuum chi2-antichi2 to two phi, with deliberately maximal removal and no source after the archive. Neither general model exclusion nor a prediction with stimulation or other loss/dilution. Temperature and yield-to-Omega checks do not establish common archive provenance.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("radiation")
    p.add_argument("normalization")
    p.add_argument("shapes", nargs="+")
    a=p.parse_args()
    rows=json.loads(Path(a.normalization).read_text())["at_fixed_archive_counts"]
    print(json.dumps(comparison(a.radiation,rows,a.shapes),indent=2,allow_nan=False))
