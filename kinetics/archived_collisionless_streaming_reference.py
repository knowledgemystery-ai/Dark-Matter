"""Conditional single-particle streaming of represented archived distributions."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import constants
from scipy.interpolate import PchipInterpolator
from scipy.special import expit, roots_legendre, zeta

from archived_scalar_pair_reaction_reference import points,snapshot_functions
from conditional_relic_normalization_reference import conversion
from three_species_decay_onsager_reference import m,mp


class Background:
    """Massive test-particle reference in a nonnegative radiation/matter/Lambda background.

    Existing high-temperature EOS extrapolation/clipping is not a certified
    extension of the table; the sampled radiation-bound check is not a proof.
    """
    @staticmethod
    def _positive_scalar(value,name):
        v=np.asarray(value)
        if v.ndim!=0 or v.dtype.kind not in "iuf" or not np.isfinite(v) or v<=0:
            raise ValueError(f"{name} must be a finite positive real scalar")
        return value

    def __init__(self,path,T_kelvin=2.72548,H0=67.36,omega_m=.3153):
        T_kelvin=self._positive_scalar(T_kelvin,"T_kelvin")
        H0=self._positive_scalar(H0,"H0")
        omega_m=self._positive_scalar(omega_m,"omega_m")
        table=np.loadtxt(path,ndmin=2)
        if table.ndim!=2 or table.shape[1]!=3 or len(table)<3 or not np.all(np.isfinite(table)):
            raise ValueError("EOS requires at least three finite three-column rows")
        t,s,g=table.T
        if np.any(np.diff(t)<=0) or np.any(t[1:]<=0) or np.any(s<=0) or np.any(g<=0):
            raise ValueError("EOS requires increasing temperatures and positive degrees of freedom")
        if not (t[0]==0 and s[0]==s[1] and g[0]==g[1]):
            raise ValueError("late EOS requires a zero-temperature row and matching first positive-temperature entropy and radiation degrees")
        self.T0=constants.k*T_kelvin/(1e9*constants.e)
        self.gs0=s[0]
        self.gr0=g[0]
        self.H0=H0
        self.om=omega_m
        h_0=H0*1000/(1e6*constants.parsec)
        rho_crit=3*h_0*h_0/(8*np.pi*constants.G)*constants.c**2
        self.ogamma=4*constants.sigma*T_kelvin**4/(constants.c*rho_crit)
        self.or0=self.ogamma*g[0]/2
        self.ol=1-self.om-self.or0
        self.aeq=self.or0/self.om
        self.D0=constants.c/1000/H0
        if (not np.all(np.isfinite([self.T0,self.ogamma,self.or0,self.ol,self.aeq,self.D0]))
                or min(self.T0,self.ogamma,self.or0,self.aeq,self.D0)<=0 or self.ol<0):
            raise ValueError("reference background requires finite positive radiation and matter and nonnegative Lambda")
        self.u=np.log(t[1:])
        self.v=np.log(self.T0)+np.log(self.gs0/s[1:])/3-self.u
        self.v_to_u=PchipInterpolator(self.v[::-1],self.u[::-1],extrapolate=False)
        self.gs=PchipInterpolator(self.u,np.log(s[1:]))
        self.gr=PchipInterpolator(self.u,np.log(g[1:]))

    def scale(self,T):
        T=self._positive_scalar(T,"temperature")
        u=np.log(T)
        gs=self.gs(u) if u>=self.u[0] else np.log(self.gs0)
        return self.T0/T*np.exp((np.log(self.gs0)-gs)/3)

    def weighted_radiation(self,a):
        a=np.asarray(a)
        if a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)) or np.any(a<=0):
            raise ValueError("scale factors must be finite positive real values")
        v=np.log(a)
        lv=np.clip(v,self.v[-1],self.v[0])
        u=self.v_to_u(lv)
        res=self.ogamma*np.exp(self.gr(u)+4*(np.log(self.gs0)-self.gs(u))/3)/2
        return np.where(v>self.v[0],self.or0,res)

    def streams(self,q,mass,ai,af,n):
        ai=self._positive_scalar(ai,"initial scale factor")
        af=self._positive_scalar(af,"final scale factor")
        mass=self._positive_scalar(mass,"mass")
        q=np.asarray(q)
        if (ai>=af or q.ndim!=1 or q.dtype.kind not in "iuf"
                or not np.all(np.isfinite(q)) or np.any(q<0)):
            raise ValueError("streaming requires ordered scales and finite nonnegative 1-D momenta")
        if isinstance(n,(bool,np.bool_)) or not isinstance(n,(int,np.integer)) or n<1:
            raise ValueError("quadrature order must be a positive integer")
        vv=np.log([ai,af])
        # Resolve EOS knots even if the species traverses the MeV period
        # in a small fraction of its eventual comoving path.
        bounds=np.unique(np.r_[vv,np.clip(self.v,*vv),
                                np.linspace(*vv,50)])
        dx,dw=roots_legendre(n)
        l,r=bounds[:-1,None],bounds[1:,None]
        u=((l+r)+(r-l)*dx)/2
        a=np.exp(u.ravel())
        weights=((r-l)/2*dw).ravel()*a
        radiation=self.weighted_radiation(a)
        den=np.sqrt(radiation+self.om*a+self.ol*a**4)
        if (not np.all(np.isfinite(radiation)) or np.any(radiation<=0)
                or not np.all(np.isfinite(den)) or np.any(den<=0)):
            raise ValueError("nonpositive or nonfinite reference expansion")
        momentum_norm=np.hypot(q[:,None],mass*a)
        vel=np.divide(q[:,None],momentum_norm,
                      out=np.zeros_like(momentum_norm),where=q[:,None]>0)
        result=self.D0*(vel@(weights/den))
        rmin=radiation.min()
        # At q=0 the exact massive geodesic displacement is zero; avoid 0*inf.
        positive=q>0
        qp=q[positive]
        ultra_rad=self.D0*(qp/mass)*(np.arcsinh(af*mass/qp)-np.arcsinh(ai*mass/qp))/np.sqrt(rmin)
        if (not np.all(np.isfinite(result)) or np.any(result<0)
                or not np.all(np.isfinite(ultra_rad)) or np.any(ultra_rad<0)
                or not np.all(result[positive]<=ultra_rad*(1+1e-10))):
            raise ValueError("streaming failed the existing sampled radiation-bound check")
        return result


def summarize(bg,p,w,ai,mass,order):
    p,w=np.asarray(p),np.asarray(w)
    if (p.ndim!=1 or w.shape!=p.shape or p.size==0
            or p.dtype.kind not in "iuf" or w.dtype.kind not in "iuf"
            or not np.all(np.isfinite(p)) or not np.all(np.isfinite(w))
            or np.any(p<0) or np.any(w<0) or np.any(p[1:]<p[:-1])):
        raise ValueError("summary requires aligned, ordered finite nonnegative momenta and weights")
    ai=Background._positive_scalar(ai,"initial scale factor")
    mass=Background._positive_scalar(mass,"mass")
    # Integer inputs must not sum or multiply in an overflowing integer dtype.
    if p.dtype.kind in "iu":
        p=p.astype(float)
    if w.dtype.kind in "iu":
        w=w.astype(float)
    with np.errstate(over="ignore",invalid="ignore",divide="ignore",under="ignore"):
        n=w.sum()
        if not np.isfinite(n) or n<=0:
            raise ValueError("summary requires finite positive represented number")
        w=w/n
        q=p*ai
        if not np.all(np.isfinite(q)):
            raise ValueError("nonfinite comoving momentum")
        T0=Background._positive_scalar(bg.T0,"present photon temperature")
        anchor=Background._positive_scalar(bg.scale(T0),"present scale anchor")
        if anchor>1.+1e-12:
            raise ValueError("summary failed the existing present scale anchor check")
        ae=Background._positive_scalar(bg.aeq,"equality scale factor")
        distances=bg.streams(q,mass,ai,ae,order)
        if (np.shape(distances)!=p.shape or not np.all(np.isfinite(distances))
                or np.any(distances<0) or not np.all(np.diff(distances)>=0.)):
            raise ValueError("summary requires finite nonnegative ordered streaming distances")
        v=q/np.hypot(q,mass*ae)
        cf=(np.cumsum(w)-w/2)
        sa=np.array([.1,.5,.9])
        out=dict(initial_number_density_GeV3=n,
            comoving_particle_momentum_over_present_photon_T_mean=float(w@q/T0),
            comoving_particle_momentum_over_present_photon_T_rms=float(np.sqrt(w@(q*q))/T0),
            mean_comoving_distance_to_equality_Mpc=float(w@distances),
            characteristic_quantiles_probability=sa.tolist(),
            free_stream_distance_quantiles_Mpc=np.interp(sa,cf,distances).tolist(),
            rms_speed_at_equality_over_c=float(np.sqrt(w@(v*v))),
            rho_over_rest_density_at_equality=float(w@np.hypot(1.,q/(mass*ae))),
            kinetic_pressure_over_energy_at_equality=float((w@((v*v)*np.hypot(1.,q/(mass*ae))))/(3*(w@np.hypot(1.,q/(mass*ae))))))
        if not all(np.all(np.isfinite(value)) for value in out.values()):
            raise ValueError("nonfinite represented summary moment")
    return out


def archive(bg,paths):
    out=[]
    for path in paths:
        snapshots=json.loads(Path(path).read_text())["snapshots"]
        if not isinstance(snapshots,list) or not snapshots or not isinstance(snapshots[-1],dict):
            raise ValueError("archive requires a nonempty snapshot list ending in a mapping")
        s=snapshots[-1]
        T=Background._positive_scalar(s["T_visible_GeV"],"snapshot temperature")
        ai=float(Background._positive_scalar(bg.scale(T),"snapshot background scale"))
        scale=Background._positive_scalar(s["scale_factor"],"archived scale factor")
        ed=np.asarray(s["lab_momentum_edges_GeV"])
        if (ed.ndim!=1 or ed.size<2 or ed.dtype.kind not in "iuf"
                or not np.all(np.isfinite(ed)) or np.any(ed<0) or np.any(ed[1:]<=ed[:-1])):
            raise ValueError("archive requires finite nonnegative strictly increasing momentum edges")
        for key in ("entropy_variable_scalar","entropy_variable_fermion"):
            th=np.asarray(s[key])
            if th.shape!=(2,ed.size-1) or th.dtype.kind not in "iuf" or not np.all(np.isfinite(th)):
                raise ValueError("archive requires two finite real entropy coefficients per cell")
        counts=np.asarray(s["represented_species_count_a3"])
        if counts.shape!=(2,) or counts.dtype.kind not in "iuf" or not np.all(np.isfinite(counts)) or np.any(counts<=0):
            raise ValueError("archive requires two finite positive represented counts")
        with np.errstate(over="ignore",under="ignore",invalid="ignore",divide="ignore"):
            ref=counts/np.float64(scale)**3
        if not np.all(np.isfinite(ref)) or np.any(ref<=0):
            raise ValueError("archive requires finite positive represented density targets")
        fp,_,fc,_=snapshot_functions(s)
        rows=[]
        for rad,ti in ((12,4),(32,7)):
            zz=[]
            for mass,f,g in ((mp,fp,1),(m,fc,4)):
                p,_,w=points(ed,mass,f,rad)
                zz.append(summarize(bg,p,w*g,ai,mass,ti))
            n=np.array([z["initial_number_density_GeV3"] for z in zz])
            if not np.all(np.isfinite(n)) or np.any(n<=0) or not np.all(abs(n/ref-1)<3e-8):
                raise ValueError("archive failed the existing represented density check")
            check_T=.001
            if T>=check_T:
                ab=bg.scale(check_T)
                den=np.pi**2/30*check_T**4*np.exp(bg.gr(np.log(check_T)))
                ene=[]
                for mass,f,g in ((mp,fp,1),(m,fc,4)):
                    nodes,_,ww=points(ed,mass,f,rad)
                    ene.append(float((ai/ab)**3*g*(ww@np.hypot(mass,nodes*ai/ab))/den))
            else:
                ene=None
            rows.append(dict(momentum_order=rad,expansion_order=ti,scalar=zz[0],stable=zz[1],
                              collisionless_represented_energy_fraction_of_visible_radiation_at_1_MeV=ene))
        for key in ("scalar","stable"):
            fld="mean_comoving_distance_to_equality_Mpc"
            low,high=(rows[i][key][fld] for i in (0,1))
            if not (np.isfinite(low) and np.isfinite(high) and low>=0 and high>0 and abs(low/high-1.)<3e-7):
                raise ValueError("archive failed the existing streaming resolution check")
        out.append(dict(snapshot=Path(path).name,T_visible_GeV=T,a_snapshot=ai,controls=rows))
    return out


def thermal_control(bg,table,mass=5.7e-6):
    mass=Background._positive_scalar(mass,"thermal reference mass")
    fac=Background._positive_scalar(conversion(table)["Omega_h2_per_GeV_times_yield"],"thermal conversion factor")
    Y=.120/(mass*fac)
    entropy=2*np.pi**2/45*bg.gs0*bg.T0**3
    temperature=(entropy*Y*(4*np.pi**2)/(3*zeta(3,1)*2))**(1/3)
    ai=bg.scale(.05)
    p,_,w=points(temperature/ai*np.r_[0.,np.geomspace(.01,80.,40)],mass,
            lambda e:expit(-np.sqrt(np.maximum((e-mass)*(e+mass),0.))*ai/temperature),14)
    r=summarize(bg,p,w*2,ai,mass,7)
    target=Background._positive_scalar(entropy*Y,"thermal represented number target")
    if not abs(r["initial_number_density_GeV3"]*ai**3/target-1.)<1e-6:
        raise ValueError("thermal reference failed the existing normalization check")
    return dict(species_mass_GeV=mass,present_reference_distribution_temperature_GeV=temperature,
                assumed_full_thermal_Omega_h2=.120,**r)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("table");p.add_argument("paths",nargs="+")
    args=p.parse_args()
    bg=Background(args.table)
    out=dict(cosmology=dict(H0_km_per_s_Mpc=bg.H0,matter_fraction=bg.om,
              present_effective_massless_radiation_fraction=bg.or0,equality_scale_factor=bg.aeq),
             controls=archive(bg,args.paths),thermal_reference=thermal_control(bg,args.table),
             scope="Exact geodesic streaming after each finite-support snapshot in prescribed reference radiation/matter/constant background; collisionless, no perturbations or transfer function, no power/halo or Lyman-alpha exclusion. Number-weighted for retained modes only.")
    print(json.dumps(out,indent=2,allow_nan=False))
