"""Independent extra collision panels without changing original integration nodes."""
from functools import lru_cache
import numpy as np
from scipy.special import expit,roots_legendre
from positive_fd_portal_quadrature_reference import PositivePortal,rule
from fd_portal_pair_elastic_mixed_tangent import mchi,gprod,mediator


class ExtraPairBoostPanel(PositivePortal):
    def __init__(self,orders,old_cap=75.,new_cap=90.):
        if not 0<old_cap<new_cap:
            raise ValueError("Require an extra boost panel beyond a positive cap")
        super().__init__(orders,tail=old_cap)
        self.new_cap=new_cap

    def geometry(self,T):
        E,q,p,w,vi=super().geometry(T)
        y,v=rule(self.orders[1])
        a,b=np.sqrt(self.tail),np.sqrt(self.new_cap)
        y0=(y[0]+1)*a/2
        jac0=v[0]*T*a*y0*p[:,0]/E
        core=w[:,0]/jac0
        z=a+(y+1)*(b-a)/2
        dq=T*(b-a)*v*z
        shift=T*z*z
        total=E[:,None]+shift
        momentum=np.sqrt(shift*(total+E[:,None]))
        return E,total,momentum,core[:,None]*dq*momentum/E[:,None],vi


@lru_cache(maxsize=10)
def angles(n):
    r,w=roots_legendre(n)
    ss=np.sqrt(1-r*r)
    phi=(np.arange(2*n)+.5)*np.pi/n
    a=r[:,None,None]*r[None,:,None]+ss[:,None,None]*ss[None,:,None]*np.cos(phi)
    return r,w,a


def kinetic_nodes(r,w,scale,lo,hi):
    a,b=np.sqrt(scale*lo),np.sqrt(scale*hi)
    z=a+(1+r)*(b-a)/2
    return z,w*(b-a)*z


def elastic_panel(T,D,flavor,n,mass_range,boost_range):
    r,w,angle=angles(n)
    ratio=max(1.,D/T)
    zm,dzm=kinetic_nodes(r,w,ratio,*mass_range)
    zb,dzb=kinetic_nodes(r,w,ratio,*boost_range)
    M,u0=mchi/T,flavor/T
    omega=w[:,None]*w[None,:]
    g=gprod/mediator**2
    pref=T**8*16/(256*np.pi**5)
    for u,d_u in zip(M+u0+zm*zm,dzm,strict=True):
        s=u*u
        p2=((u-M-u0)*(u+M+u0)*(u-M+u0)*(u+M-u0))/(4*s)
        t=-2*p2*(1-angle)
        t0=s-M*M-u0*u0
        spin=2*g*g*(t0*t0+(t0+t)**2+2*(M*M+u0*u0)*t)/(1-t/(mediator/T)**2)**2
        am=spin.mean(axis=2)*omega
        L=u+zb*zb
        P=np.sqrt((L-u)*(L+u))
        E=(L[:,None]*(s+M*M-u0*u0)/(2*u)+P[:,None]*np.sqrt(p2)*r)/u
        v=expit(E-L[:,None])
        W=pref*(d_u*dzb*P*p2/u)[:,None,None]*am*v[:,:,None]*(1-v)[:,None,:]
        if np.any(W<0):
            raise ArithmeticError("Nonpositive-direction elastic quadrature")
        yield E*T,W
