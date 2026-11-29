"""Exact visible-occupation derivatives at fixed physical event momenta."""
import numpy as np
from scipy.special import expit,roots_legendre
from fd_portal_lepton_nullcline_cross import rule,leptons
from timelike_portal_onsager_coverage_reference import V as mediator,mchi,gprod

def pair_derivative(portal, T, D):
    """Derivative of the bare visible event weights with respect to log temperature."""
    E, q, k, W, vi = portal.geometry(max(T,D))
    z, w = rule(portal.orders[2])
    z, w = (z+1)/2, w/2
    L2 = (3*z*z-1)/2
    offset = k[:,:,None]*np.sqrt(vi)[:,None,None]*z/2
    ea, eb = q[:,:,None]/2-offset, q[:,:,None]/2+offset
    gross = np.zeros((2,*ea.shape))
    for m in leptons:
        use = E > 2*m
        fv = 1-4*m*m/E[use]**2
        v = vi[use]
        off = k[use,:,None]*np.sqrt(fv)[:,None,None]*z/2
        va,vb = (q[use,:,None]/2-off)/T, (q[use,:,None]/2+off)/T
        sp = ((2/3)*v*fv/(3-v-fv+v*fv/3))[:,None,None]
        amp = W[use]*((1+2*m*m/E[use]**2)*np.sqrt(fv))[:,None]
        for i, f1, f2 in ((0, -va,-vb),(1,va,vb)):
            vis = expit(f1)*expit(f2)*(f1*expit(-f1)+f2*expit(-f2))*(-1)
            ang = (vis@w)[:,:,None] + sp*(vis@(w*L2))[:,:,None]*L2
            gross[i,use] += amp[:,:,None]*ang*w
    if np.any(ea < mchi) or np.any(eb < mchi):
        raise ArithmeticError('Expected admissible daughter energies')
    return ea.ravel(),eb.ravel(),*[x.ravel() for x in gross]


def elastic_derivative(T,D,flavor,n,cut):
    """Derivative of the bare visible elastic weight at fixed physical event kinematics."""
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
        spin=2*g*g*(t0*t0+(t0+t)**2+2*(M*M+u0*u0)*t)/(1-t/(mediator/T)**2)**2
        am=spin.mean(axis=2)*omega
        L=u+z*z
        P=np.sqrt((L-u)*(L+u))
        E=(L[:,None]*(s+M*M-u0*u0)/(2*u)+P[:,None]*np.sqrt(p2)*r)/u
        v=expit(E-L[:,None])
        W=pref*(d_u*dz*P*p2/u)[:,None,None]*am*v[:,:,None]*(1-v)[:,None,:]
        if np.any(W<0):
            raise ArithmeticError('Visible-phase directed weights must stay positive')
        visible=L[:,None]-E
        dlog=visible[:,:,None]*(1-v)[:,:,None]-visible[:,None,:]*v[:,None,:]
        yield E*T,W*dlog
