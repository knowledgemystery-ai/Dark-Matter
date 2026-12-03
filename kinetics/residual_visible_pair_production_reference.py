"""Prescribed-background size of the omitted vacuum production after 12 MeV."""
import argparse,json
from pathlib import Path
import numpy as np

from continuum_dark_normal_capacity_reference import rule
from empty_lepton_pair_spectrum_reference import Source
from late_radiation_background_reference import TabulatedRadiation, _finite_scalar
from sm_dark_entropy_exchange_reference import MPL
from three_species_decay_onsager_reference import m,M


def interval(bg,lo,hi,order,time):
    lo=_finite_scalar(lo,"lower interval temperature")
    hi=_finite_scalar(hi,"upper interval temperature")
    if not 0.<lo<=hi:
        raise ValueError("interval temperatures must be positive and ordered")
    a,b=np.log([lo,hi])
    if not bg.sg.x[0]<=a<=b<=bg.sg.x[-1]:
        raise ValueError("interval outside retained EOS knots")
    src=[Source(order,dark_mass=x) for x in (m,M)]
    x,w=rule(time)
    edges=np.unique(np.r_[a,np.clip(bg.sg.x,a,b),b])
    count=np.zeros(2)
    for l,r in zip(edges,edges[1:]):
        for u,weight in zip((l+r)/2+(r-l)/2*x,w*(r-l)/2):
            T=np.exp(u)
            s=2*np.pi**2/45*np.exp(bg.entropy_log(u))
            H=np.sqrt(np.pi**2/90*np.exp(4*u+bg.rg(u)))/MPL
            slope=3+bg.sg.derivative()(u)
            if not np.isfinite(T) or T<=0. or not np.isfinite(s) or s<=0. or not np.isfinite(H) or H<=0. or not np.isfinite(slope) or slope<0.:
                raise ValueError("invalid sampled radiation entropy clock or density")
            measure=weight*slope/(3*H*s)
            if not np.isfinite(measure) or measure<0.:
                raise ValueError("sampled production measure must be finite and nonnegative")
            for j,f in enumerate(src):
                rate=f.event_moments(T)[3].sum()
                if not np.isfinite(rate) or rate<0.:
                    raise ValueError("sampled vacuum pair rate must be finite and nonnegative")
                count[j]+=measure*2*rate
                if not np.isfinite(count[j]):
                    raise ValueError("integrated pair count is not representable")
    return count


def _channel_pair(values,name,positive=False):
    if not isinstance(values,(list,tuple,np.ndarray)) or np.shape(values)!=(2,):
        raise ValueError(f"{name} must contain exactly two channels")
    result=np.array([_finite_scalar(v,name) for v in values])
    if np.any(result<0.) or (positive and np.any(result<=0.)):
        raise ValueError(f"{name} outside the required nonnegative/positive domain")
    return result


def test(file,base):
    if not isinstance(base,dict) or "yield_per_channel" not in base:
        raise ValueError("missing 12 MeV cumulative yield")
    den=_channel_pair(base["yield_per_channel"],"12 MeV cumulative yield",positive=True)
    bg=TabulatedRadiation(file,.012)
    rows=[]
    for lo,hi in ((.0093,.012),(.004,.0093),(.001,.004)):
        a=_channel_pair(interval(bg,lo,hi,(8,18,14),5),"coarse quadrature yield")
        b=_channel_pair(interval(bg,lo,hi,(11,28,18),8),"fine quadrature yield",positive=True)
        with np.errstate(divide="ignore",invalid="ignore",over="ignore",under="ignore"):
            d=np.max(abs(a/b-1.))
            ratio=b/den
        if not np.isfinite(d) or not d<3e-4:
            raise ValueError("residual pair quadrature fails the existing convergence tolerance")
        if not np.all(np.isfinite(ratio)) or np.any(ratio<=0.):
            raise ValueError("relative cumulative yield is not positive and representable")
        rows.append(dict(T_GeV=[lo,hi],additional_yield_per_channel=b.tolist(),
                         relative_to_each_12_MeV_cumulative_yield=ratio.tolist(),
                         relative_quadrature_change=float(d)))
    return rows


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("radiation_table")
    p.add_argument("source_reference")
    a=p.parse_args()
    raw=json.loads(Path(a.source_reference).read_text())["rows"]
    r=next(x for x in raw if x["T_visible_GeV"]==.012)
    print(json.dumps(dict(rows=test(a.radiation_table,r),scope="prescribed adiabatic visible radiation and vacuum production, not a late inverse-reaction bound"),indent=2,allow_nan=False))
