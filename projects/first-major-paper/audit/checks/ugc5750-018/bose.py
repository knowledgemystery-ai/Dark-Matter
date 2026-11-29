import numpy as np
import scipy.constants as C
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar, minimize
from scipy.special import gamma
import mpmath as mp
import json
from scipy.interpolate import PchipInterpolator
# Load only the shared definitions, not their executed report.
from contextlib import redirect_stdout
import io
with redirect_stdout(io.StringIO()):
    import replay as base
Z=float(mp.zeta(1.5)); D=56.0 # Mpc; adopted distance for UGC5750 in de Blok et al. 2001
ARCSEC_KPC=D*1000*np.pi/(180*3600)
KPC=1e3*C.parsec
MASS_PER_EV=C.e/C.c**2
# Eq. 53: m^4= sqrt(pi/2)*hbar^3 / (G nu R^2 V0).
K=np.sqrt(np.pi/2)*C.hbar**3/(C.G*KPC**2*1e3*MASS_PER_EV**4)

def density_interp(n):
    # Li(3/2, exp(-t)) via convergent Jonquiere expansion for t<=1, positive sum for t>=1.
    co=np.array([float(mp.zeta(1.5-k)*(-1)**k/mp.factorial(k)) for k in range(18)])
    def exact(t):
        t=np.asarray(t); out=np.empty_like(t);i=t<=1
        out[i]=np.polynomial.polynomial.polyval(t[i],co)+gamma(-.5)*np.sqrt(t[i]);j=np.arange(1,51)
        out[~i]=np.sum(np.exp(-t[~i,None]*j)/j**1.5,axis=1)
        return out
    y=np.linspace(0,np.sqrt(40),n); v=exact(y*y);p=PchipInterpolator(y,np.log(v))
    def f(t):
        t=max(0.,float(t));return np.exp(float(p(np.sqrt(t)))) if t<=40 else np.exp(-t)
    # independently verify at selected t against high precision mpmath polylog
    tt=[0,1e-10,1e-6,.01,.1,.99,1,1.01,5,10,20,39]
    err=max(abs(f(t)/float(mp.polylog(1.5,mp.exp(-t)))-1) for t in tt)
    assert err<2e-7,err
    return f,err

def shape(nu,dens,rtol,max_x):
    y0=0 if nu>=Z else brentq(lambda y:dens(y)-nu,0,60,xtol=1e-13)
    a=1e-6
    sol=solve_ivp(lambda l,y:[y[1],np.exp(2*l)*dens(y0+y[0])/nu-y[1]],(np.log(a),np.log(max_x)),[a*a/6,a*a/3],rtol=rtol,atol=rtol*1e-4,dense_output=True,max_step=.25)
    assert sol.success
    def h(x):
        return np.sqrt(sol.sol(np.log(x))[1])
    return h

def critical(rows,dens,rtol,nu):
    r,v,s=rows.T; r=r*ARCSEC_KPC
    h=shape(nu,dens,rtol,1e4)
    def c(l):
        R=np.exp(l);g=h(r/R);V=np.sum(g*v/s**2)/np.sum(g*g/s**2);q=np.sum(((V*g-v)/s)**2);return q,R,V
    grid=np.linspace(-5,5,161);i=np.argmin([c(l)[0] for l in grid]);opt=minimize_scalar(lambda l:c(l)[0],bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-10});q,R,V=c(opt.x)
    return dict(nu=nu,chi2=q,R_kpc=R,V0_kms=V,m_eV=(K/(nu*R*R*V))**.25,reduced_dof_8=q/8,reduced_dof_7=q/7)

def fixed_mass(rows,dens,rtol,m):
    r,v,s=rows.T;r=r*ARCSEC_KPC
    def c(x):
        R=np.exp(x[0]);nu=np.exp(x[1])*Z;V=K/(m**4*nu*R*R)
        h=shape(nu,dens,rtol,max(2.,1.01*max(r)/R));g=h(r/R)
        return float(np.sum(((V*g-v)/s)**2))
    bounds=[(-3,4),(-15,0)]
    # Starts near IS and critical, explicitly within fixed-mass domain. Same objective, no data selection.
    starts=[]
    for R,V in [(2.7,51),(3.5,74),(1.5,70),(5,75),(1,100)]:
        nu=min(Z,K/(m**4*R*R*V));starts.append([np.log(R),np.log(nu/Z)])
    opts=[minimize(c,x,method='L-BFGS-B',bounds=bounds,options={'ftol':1e-13,'gtol':1e-6,'maxiter':100}) for x in starts]
    o=min(opts,key=lambda x:x.fun);R=np.exp(o.x[0]);nu=np.exp(o.x[1])*Z;V=K/(m**4*nu*R*R)
    return dict(m_eV=m,nu=nu,R_kpc=R,V0_kms=V,chi2=o.fun,reduced_dof_8=o.fun/8,starts=[{'chi2':float(x.fun),'success':bool(x.success)} for x in opts])

out={'distance_Mpc':D,'arcsec_kpc':ARCSEC_KPC,'critical_nu':Z,'K':K,'source':'https://arxiv.org/pdf/2107.06237 Eq 29, 32, 50-53; DensePak rows in replay.py','levels':[]}
for n,rtol in [(8193,1e-9),(16385,1e-11)]:
    d,err=density_interp(n)
    out['levels'].append(dict(n=n,rtol=rtol,polylog_control_relative_max=err,critical=critical(base.DENSE,d,rtol,Z),rounded_nu=critical(base.DENSE,d,rtol,2.61),fixed86=fixed_mass(base.DENSE,d,rtol,86)))
print(json.dumps(out,indent=2,allow_nan=False))
