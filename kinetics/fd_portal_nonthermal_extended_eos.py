"""Exact upward EOS checkpoint plus a thermodynamic lower-knot extension."""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline,PchipInterpolator
from scipy.optimize import brentq
from sm_dark_entropy_exchange_reference import StandardModel,C


class ExtendedEOS:
    def __init__(self,file:Path):
        self.original=StandardModel(file)
        self.join=np.exp(self.original.lo)
        T,g,_=np.loadtxt(file).T
        low=T<self.join-4e-16
        q=np.r_[T[low],self.join]
        if len(q)<3:
            raise ValueError("Need exact lower EOS knots and old boundary")
        _,self.p0,s0,c0=self.original.state(self.join)
        s=np.r_[4*C/3*T[low]**3*g[low],s0]
        slopes=PchipInterpolator(q,s).derivative()(q)
        slopes[-1]=c0/self.join
        self.spline=CubicHermiteSpline(q,s,slopes,extrapolate=False)
        self.integral=self.spline.antiderivative()
        self.slope=self.spline.derivative()
        self.lo=np.log(q[0])
        self.hi=self.original.hi
        a=np.linspace(q[0],self.join,1001)
        if not np.all(self.slope(a)>0.):
            raise ArithmeticError("Lower-lane entropy must be increasing")

    def state(self,T):
        if T>=self.join:
            return self.original.state(T)
        if not np.exp(self.lo)*(1-2e-15)<=T<self.join:
            raise ValueError("No lower EOS extrapolation")
        T=max(T,self.spline.x[0])
        s=float(self.spline(T))
        p=float(self.p0+self.integral(T)-self.integral(self.join))
        rho=T*s-p
        cv=float(T*self.slope(T))
        if rho<=0. or cv<=0.:
            raise ArithmeticError("Attached EOS produced a nonphysical state")
        return rho,p,s,cv


def recover_with_safe_bracket(eos,T,delta_s):
    target=eos.state(T)[2]+delta_s
    # Preserve exactly the prior bracket on the part of the chart where
    # all states sampled by the original solver are in original support.
    a,b=max(T*.95,np.exp(eos.lo+2e-14)),min(T*1.05,np.exp(eos.hi-2e-14))
    if eos.state(a)[2]>target or eos.state(b)[2]<target:
        raise ValueError("Requested entropy is outside the EOS recovery bracket")
    return brentq(lambda z:eos.state(z)[2]-target,a,b,xtol=2e-15)
