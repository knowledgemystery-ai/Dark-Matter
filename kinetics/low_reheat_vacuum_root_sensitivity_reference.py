"""Conditional perturbations of the low-reheat vacuum number normalization."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from conditional_relic_normalization_reference import conversion
from empty_lepton_pair_spectrum_reference import Source
from late_radiation_background_reference import TabulatedRadiation
from sm_dark_entropy_exchange_reference import MPL
from three_species_decay_onsager_reference import M,m,mp


class NumberFold:
    def __init__(self,table,masses,order,time):
        self.bg=TabulatedRadiation(table,.009)
        self.mass=np.asarray(masses)
        self.src=[Source(order,dark_mass=x) for x in (*masses,M)]
        self.x,self.w=roots_legendre(time)
        lo,hi=np.log([.001,.025])
        self.edges=np.unique(np.clip(np.r_[lo,hi,self.bg.sg.x],lo,hi))
        panel=[self.panel(a,b) for a,b in zip(self.edges[:-1],self.edges[1:])]
        with np.errstate(over="ignore",invalid="ignore"):
            self.cum=np.cumsum(np.vstack([np.zeros(len(self.src)),panel]),axis=0)
        if not np.all(np.isfinite(self.cum)) or np.any(self.cum<0.):
            raise ValueError("NumberFold cumulative counts must be finite and nonnegative")

    def rate_vec(self,u):
        T=np.exp(u)
        slope=3.+self.bg.sg.derivative()(u)
        if not np.isfinite(slope) or slope<=0.:
            raise ValueError("sampled log-entropy slope must be finite and positive")
        with np.errstate(over="ignore",under="ignore",invalid="ignore",divide="ignore"):
            s=2*np.pi**2/45*np.exp(self.bg.entropy_log(u))
            H=np.sqrt(np.pi**2/90*np.exp(4*u+self.bg.rg(u)))/MPL
            denominator=3*H*s
            if not np.isfinite(denominator) or denominator<=0.:
                raise ValueError("NumberFold measure denominator must be finite and positive")
            measure=slope/denominator
        if not np.isfinite(measure) or measure<=0.:
            raise ValueError("NumberFold measure must be finite and positive")
        counts=[]
        with np.errstate(over="ignore",under="ignore",invalid="ignore"):
            for src in self.src:
                N=src.event_moments(T)[3]
                if (type(N) is not np.ndarray or N.dtype.kind!="f" or N.size==0
                        or not np.all(np.isfinite(N)) or np.any(N<0.)):
                    raise ValueError("NumberFold source event counts must be nonempty finite nonnegative floating arrays")
                count=N.sum()
                if not np.isfinite(count) or count<0.:
                    raise ValueError("NumberFold source event-count sum must be finite and nonnegative")
                counts.append(count)
            counts=np.array(counts)
            rates=2*measure*counts
        if (not np.all(np.isfinite(rates)) or np.any(rates<0.)
                or np.any((counts>0.)&(rates==0.))):
            raise ValueError("NumberFold source rates must be finite, nonnegative and representably positive for positive counts")
        return rates

    def panel(self,a,b):
        if not np.isfinite(a) or not np.isfinite(b) or b<a:
            raise ValueError("NumberFold panel bounds must be finite and ordered")
        if b==a:
            return np.zeros(len(self.src))
        u=(a+b)/2+(b-a)/2*self.x
        rates=np.asarray([self.rate_vec(x) for x in u])
        with np.errstate(over="ignore",invalid="ignore"):
            result=(self.w@rates)*(b-a)/2
        if not np.all(np.isfinite(result)) or np.any(result<0.):
            raise ValueError("NumberFold panel counts must be finite and nonnegative")
        return result

    def at(self,T):
        # The cumulative integral is defined on the closed 1--25 MeV interval.
        if isinstance(T,(bool,np.bool_)) or not isinstance(T,(int,float,np.integer,np.floating)):
            raise ValueError("NumberFold temperature must be a real numeric scalar")
        value=T.item() if isinstance(T,np.generic) else T
        if not .001<=value<=.025:
            raise ValueError("NumberFold temperature outside [0.001, 0.025] GeV")
        u=np.log(T)
        if not self.edges[0]<=u<=self.edges[-1]:
            raise ValueError("represented log temperature outside NumberFold interval")
        if u==self.edges[-1]:
            return self.cum[-1].copy()
        j=np.searchsorted(self.edges,u,side="right")-1
        partial=self.panel(self.edges[j],u)
        with np.errstate(over="ignore",invalid="ignore"):
            result=self.cum[j]+partial
        if not np.all(np.isfinite(result)) or np.any(result<0.):
            raise ValueError("NumberFold queried counts must be finite and nonnegative")
        return result


def run(eos):
    masses=m*np.array([.9,1.0,1.1])
    nfactor=conversion(eos)["Omega_h2_per_GeV_times_yield"]
    target=.120
    controls=[]
    for order,t in (((6,15,12),4),((10,25,18),6)):
        K=NumberFold(eos,masses,order,t)
        rows=[]
        for j,mj in enumerate(masses):
            def f(T,fac=1.):
                R=K.at(T)
                with np.errstate(over="ignore",under="ignore",invalid="ignore"):
                    counts=np.array([R[-1],R[j]+R[-1]])
                    if not np.all(np.isfinite(counts)) or np.any(counts<0.):
                        raise ValueError("NumberFold retained counts must be finite and nonnegative")
                    omega=fac*fac*nfactor*np.array([mp*counts[0],mj*counts[1]])
                if (not np.all(np.isfinite(omega)) or np.any(omega<0.)
                        or np.any((counts>0.)&(omega==0.))):
                    raise ValueError("NumberFold conditional Omega must be finite, nonnegative and representably positive for positive counts")
                return omega
            def root(fac):
                return brentq(lambda T:f(T,fac)[1]-target,.004,.016,xtol=1e-12)
            nom=root(1.)
            g=K.at(nom)
            gp=K.rate_vec(np.log(nom))
            log_slope=(gp[j]+gp[-1])/(g[j]+g[-1])
            h=1e-4
            dif=(np.log(f(nom*np.exp(h))[1])-np.log(f(nom*np.exp(-h))[1]))/(2*h)
            if not abs(log_slope/dif-1)<2e-7:
                raise ValueError("NumberFold log-count slope finite-difference check failed")
            rminus,rplus=root(1.-h),root(1.+h)
            epsd=(np.log(rplus)-np.log(rminus))/(np.log(1.+h)-np.log(1.-h))
            if not abs(epsd/(-2/log_slope)-1)<2e-7:
                raise ValueError("NumberFold mixing slope finite-difference check failed")
            rows.append(dict(stable_mass_GeV=mj,root_visible_reheat_GeV=nom,
                scalar_direct_prompt_omega_h2_at_root=f(nom)[0],
                local_log_count_slope_to_log_TR=log_slope,
                local_log_root_slope_to_log_portal_mixing=-2/log_slope,
                finite_difference_TR_slope=dif,finite_difference_mixing_slope=epsd,
                stable_omega_at_minus_plus1pct_TR=[f(nom*x)[1] for x in (.99,1.01)],
                roots_for_mixing_multipliers_0p9_1p1_GeV=[root(.9),root(1.1)]))
        controls.append(dict(order=order,time_order=t,rows=rows))
    num=max(abs(a["root_visible_reheat_GeV"]/b["root_visible_reheat_GeV"]-1.)
       for a,b in zip(controls[0]["rows"],controls[1]["rows"]))
    if not num<5e-5:
        raise ValueError("NumberFold root refinement check failed")
    return dict(reference_stable_Omega_h2=target,eos_sha256=hashlib.sha256(Path(eos).read_bytes()).hexdigest(),
                max_root_refinement_difference=num,controls=controls,
                scope="Vacuum final states, exact FD incoming leptons, prompt heavy decay counts, prescribed thermal radiation from instant reheating to 1 MeV. Mixing variation multiplies the fixed spectral normalization by epsilon squared at fixed widths and masses. No feedback, inverse depletion, dark reactions, dominant scalar or fit.")


if __name__=="__main__":
    p=argparse.ArgumentParser(); p.add_argument("eos"); a=p.parse_args()
    print(json.dumps(run(a.eos),indent=2,allow_nan=False))
