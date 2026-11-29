"""Same quadratures in a declared zero-transfer propagator control."""
import numpy as np
from scipy.special import expit,roots_legendre
from positive_fd_portal_quadrature_reference import PositivePortal
from timelike_portal_onsager_coverage_reference import V as mediator,mchi,gprod,width


class ContactPortal(PositivePortal):
    def geometry(self,T):
        E,q,p,W,v=super().geometry(T)
        ratio=((E**2-mediator**2)**2+(mediator*width)**2)/(mediator**4+(mediator*width)**2)
        return E,q,p,W*ratio[:,None],v


def elastic_rows_contact(T,D,flavor,n,cut):
    """Same retained elastic quadrature with the t=0 propagator normalization."""
    M,u0=mchi/T,flavor/T
    r,w=roots_legendre(n)
    z=(1+r)*np.sqrt(cut*max(1.,D/T))/2
    dz=w*np.sqrt(cut*max(1.,D/T))*z
    ss=np.sqrt(1-r*r)
    phi=(np.arange(2*n)+.5)*np.pi/n
    angle=r[:,None,None]*r[None,:,None]+ss[:,None,None]*ss[None,:,None]*np.cos(phi)
    omega=w[:,None]*w[None,:]
    g=gprod/mediator**2
    pref=T**8*16/(256*np.pi**5)
    for u,d_u in zip(M+u0+z*z,dz,strict=True):
        s=u*u
        p2=((u-M-u0)*(u+M+u0)*(u-M+u0)*(u+M-u0))/(4*s)
        t=-2*p2*(1-angle)
        t0=s-M*M-u0*u0
        spin=2*g*g*(t0*t0+(t0+t)**2+2*(M*M+u0*u0)*t)
        am=spin.mean(axis=2)*omega
        L=u+z*z
        P=np.sqrt((L-u)*(L+u))
        E=(L[:,None]*(s+M*M-u0*u0)/(2*u)+P[:,None]*np.sqrt(p2)*r)/u
        v=expit(E-L[:,None])
        W=pref*(d_u*dz*P*p2/u)[:,None,None]*am*v[:,:,None]*(1-v)[:,None,:]
        if np.any(W<0):
            raise ArithmeticError('Visible-phase directed weights must stay positive')
        yield E*T,W



class LinearTransferPortal(ContactPortal):
    """First-order pair dependence at zero invariant mass."""
    def geometry(self,T):
        E,q,p,W,v=super().geometry(T)
        rate=1+2*mediator**2*E**2/(mediator**4+(mediator*width)**2)
        return E,q,p,W*rate[:,None],v


def elastic_rows_linear_transfer(T,D,flavor,n,cut):
    """Same retained elastic quadrature with a first-order t propagator."""
    M,u0=mchi/T,flavor/T
    r,w=roots_legendre(n)
    z=(1+r)*np.sqrt(cut*max(1.,D/T))/2
    dz=w*np.sqrt(cut*max(1.,D/T))*z
    ss=np.sqrt(1-r*r)
    phi=(np.arange(2*n)+.5)*np.pi/n
    angle=r[:,None,None]*r[None,:,None]+ss[:,None,None]*ss[None,:,None]*np.cos(phi)
    omega=w[:,None]*w[None,:]
    g=gprod/mediator**2
    pref=T**8*16/(256*np.pi**5)
    for u,d_u in zip(M+u0+z*z,dz,strict=True):
        s=u*u
        p2=((u-M-u0)*(u+M+u0)*(u-M+u0)*(u+M-u0))/(4*s)
        t=-2*p2*(1-angle)
        t0=s-M*M-u0*u0
        weight=1+2*t/(mediator/T)**2
        if np.any(weight<=0):
            raise ArithmeticError("Linear elastic transfer correction is not positive on this support")
        spin=2*g*g*(t0*t0+(t0+t)**2+2*(M*M+u0*u0)*t)
        am=(spin*weight).mean(axis=2)*omega
        L=u+z*z
        P=np.sqrt((L-u)*(L+u))
        E=(L[:,None]*(s+M*M-u0*u0)/(2*u)+P[:,None]*np.sqrt(p2)*r)/u
        v=expit(E-L[:,None])
        W=pref*(d_u*dz*P*p2/u)[:,None,None]*am*v[:,:,None]*(1-v)[:,None,:]
        if np.any(W<0):
            raise ArithmeticError('Visible-phase directed weights must stay positive')
        yield E*T,W



class ContactMatchedMassPortal(PositivePortal):
    """Change the finite propagator at fixed zero-invariant normalization."""
    def __init__(self,orders,tail,mass_scale):
        super().__init__(orders,tail=tail)
        self.scale=mass_scale

    def geometry(self,T):
        E,q,p,W,v=super().geometry(T)
        # Keep width/mass fixed. All evaluated retained events lie below both poles.
        M=mediator*self.scale
        w=width*self.scale
        old=((E**2-mediator**2)**2+(mediator*width)**2)/(mediator**4+(mediator*width)**2)
        new=((E**2-M**2)**2+(M*w)**2)/(M**4+(M*w)**2)
        return E,q,p,W*(old/new)[:,None],v


def elastic_rows_mass_scaled(T,D,flavor,n,cut,mass_scale=1.):
    """Same t=0 normalization, varied physical mediator mass in the t factor."""
    M,u0=mchi/T,flavor/T
    r,w=roots_legendre(n)
    z=(1+r)*np.sqrt(cut*max(1.,D/T))/2
    dz=w*np.sqrt(cut*max(1.,D/T))*z
    ss=np.sqrt(1-r*r)
    phi=(np.arange(2*n)+.5)*np.pi/n
    angle=r[:,None,None]*r[None,:,None]+ss[:,None,None]*ss[None,:,None]*np.cos(phi)
    omega=w[:,None]*w[None,:]
    g=gprod/mediator**2
    pref=T**8*16/(256*np.pi**5)
    for u,d_u in zip(M+u0+z*z,dz,strict=True):
        s=u*u
        p2=((u-M-u0)*(u+M+u0)*(u-M+u0)*(u+M-u0))/(4*s)
        t=-2*p2*(1-angle)
        t0=s-M*M-u0*u0
        spin=2*g*g*(t0*t0+(t0+t)**2+2*(M*M+u0*u0)*t)
        spin=spin/(1-t/(mediator*mass_scale/T)**2)**2
        am=spin.mean(axis=2)*omega
        L=u+z*z
        P=np.sqrt((L-u)*(L+u))
        E=(L[:,None]*(s+M*M-u0*u0)/(2*u)+P[:,None]*np.sqrt(p2)*r)/u
        v=expit(E-L[:,None])
        W=pref*(d_u*dz*P*p2/u)[:,None,None]*am*v[:,:,None]*(1-v)[:,None,:]
        if np.any(W<0):
            raise ArithmeticError('Visible-phase directed weights must stay positive')
        yield E*T,W



class QuadraticTransferPortal(ContactPortal):
    """Second-order pair dependence at zero invariant mass."""
    def geometry(self,T):
        E,q,p,W,v=super().geometry(T)
        D0=mediator**4+(mediator*width)**2
        a=2*mediator**2/D0
        b=1/D0
        S=E**2
        rate=1+a*S+(a*a-b)*S*S
        return E,q,p,W*rate[:,None],v


def elastic_rows_quadratic_transfer(T,D,flavor,n,cut):
    """Same retained elastic quadrature with a second-order t propagator."""
    M,u0=mchi/T,flavor/T
    r,w=roots_legendre(n)
    z=(1+r)*np.sqrt(cut*max(1.,D/T))/2
    dz=w*np.sqrt(cut*max(1.,D/T))*z
    ss=np.sqrt(1-r*r)
    phi=(np.arange(2*n)+.5)*np.pi/n
    angle=r[:,None,None]*r[None,:,None]+ss[:,None,None]*ss[None,:,None]*np.cos(phi)
    omega=w[:,None]*w[None,:]
    g=gprod/mediator**2
    pref=T**8*16/(256*np.pi**5)
    for u,d_u in zip(M+u0+z*z,dz,strict=True):
        s=u*u
        p2=((u-M-u0)*(u+M+u0)*(u-M+u0)*(u+M-u0))/(4*s)
        t=-2*p2*(1-angle)
        t0=s-M*M-u0*u0
        u_transfer=t/(mediator/T)**2
        weight=1+2*u_transfer+3*u_transfer**2
        if np.any(weight<=0):
            raise ArithmeticError("Quadratic elastic transfer correction is not positive on this support")
        spin=2*g*g*(t0*t0+(t0+t)**2+2*(M*M+u0*u0)*t)
        am=(spin*weight).mean(axis=2)*omega
        L=u+z*z
        P=np.sqrt((L-u)*(L+u))
        E=(L[:,None]*(s+M*M-u0*u0)/(2*u)+P[:,None]*np.sqrt(p2)*r)/u
        v=expit(E-L[:,None])
        W=pref*(d_u*dz*P*p2/u)[:,None,None]*am*v[:,:,None]*(1-v)[:,None,:]
        if np.any(W<0):
            raise ArithmeticError('Visible-phase directed weights must stay positive')
        yield E*T,W

