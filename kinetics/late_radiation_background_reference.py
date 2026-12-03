"""Late photon-temperature clock from the external central radiation table."""
import argparse,json
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from sm_dark_entropy_exchange_reference import MPL


def _finite_scalar(value,name):
    if isinstance(value,(bool,np.bool_)) or not isinstance(value,(int,float,np.integer,np.floating)):
        raise ValueError(f"{name} must be a real numeric scalar")
    try:
        value=float(value)
    except (OverflowError,ValueError) as exc:
        raise ValueError(f"{name} is not representable") from exc
    if not np.isfinite(value):
        raise ValueError(f"{name} must be finite")
    return value


class TabulatedRadiation:
    def __init__(self,file,start):
        start=_finite_scalar(start,"initial temperature")
        if start<=0.:
            raise ValueError("initial temperature must be positive")
        data=np.loadtxt(file,ndmin=2)
        if data.shape[1]!=3 or not np.all(np.isfinite(data[:,0])) or np.any(data[:,0]<0.):
            raise ValueError("EOS requires three columns and finite nonnegative temperatures")
        t,s,g=data.T
        keep=(t>0.)&(t<=1.1)
        t,s,g=[x[keep] for x in (t,s,g)]
        if len(t)<2 or not np.all(np.diff(t)>0.) or not np.all(np.isfinite(s)) or not np.all(np.isfinite(g)) or np.any(s<=0.) or np.any(g<=0.):
            raise ValueError("retained EOS knots must be finite, increasing and positive")
        u=np.log(t)
        self.sg=PchipInterpolator(u,np.log(s),extrapolate=False)
        self.rg=PchipInterpolator(u,np.log(g),extrapolate=False)
        self.lo,self.initial=np.log(t[0]),np.log(start)
        if not u[0]<self.initial<u[-1]:
            raise ValueError("initial temperature must lie inside retained EOS knots")
        self.s0=self.entropy_log(self.initial)

    def entropy_log(self,u):
        u=_finite_scalar(u,"log temperature")
        if not self.sg.x[0]<=u<=self.sg.x[-1]:
            raise ValueError("log temperature outside retained EOS knots")
        return _finite_scalar(3*u+self.sg(u),"log entropy")

    def state(self,b):
        b=_finite_scalar(b,"expansion factor")
        if b<1.:
            raise ValueError("expansion factor must be at least one")
        if b==1.: u=self.initial
        else:
            target=self.s0-3*np.log(b)
            if target<self.entropy_log(self.lo):
                raise ValueError("late clock outside positive-temperature EOS table")
            u=brentq(lambda x:self.entropy_log(x)-target,self.lo,self.initial,xtol=4e-14)
        T=np.exp(u)
        rho=np.pi**2/30*np.exp(4*u+self.rg(u))
        defect=(self.entropy_log(u)-self.s0)+3*np.log(b)
        if not abs(defect)<2e-12:
            raise ValueError("late clock fails the existing entropy residual tolerance")
        if not np.isfinite(T) or T<=0. or not np.isfinite(rho) or rho<=0.:
            raise ValueError("late clock temperature and density must be finite and positive")
        return float(T),float(rho)


def test(path,start=.01199971):
    bg=TabulatedRadiation(path,start)
    a=[]
    for b in (1.,3.,12.,24.,100.,346.,410.):
        T,r=bg.state(b)
        H=np.sqrt(r/3)/MPL
        lower=np.sqrt(np.pi**2/45)*(start/b)**2/MPL
        assert H>lower
        a.append(dict(b=b,photon_temperature_GeV=T,Hubble_radiation_GeV=H,
                      radiation_H_over_freely_redshifted_photon_only=H/lower))
    return a


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument('eos')
    x=p.parse_args()
    print(json.dumps(dict(rows=test(x.eos)),indent=2,allow_nan=False))
