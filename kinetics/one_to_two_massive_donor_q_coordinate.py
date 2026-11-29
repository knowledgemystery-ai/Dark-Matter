"""Independent exact q/E versus parent/angle check for a massive donor and massless scalar."""
import argparse
import json
import math

from scipy.integrate import quad
from scipy.special import expit

M=.1
P_HI=26.
E_HI=math.hypot(P_HI,M)
XI=.99
CUT=.001
G=4.


def integrate(m,cut,seeded):
    K=(M-m)*(M+m)/2.
    if K<=0:
        raise ValueError('Positive two-body phase space required')
    f=K/M**2
    qlo=K/(E_HI+P_HI);qhi=f*(E_HI+P_HI)
    if not qlo<cut<qhi:
        raise ArithmeticError('Cold cut inside retained support required')
    def F(E,q):
        if E-q<m-3e-14:
            raise ArithmeticError('One-sided exact scalar-energy support violated the donor mass shell')
        return expit(-E)*(expit((E-q)/XI) if seeded else 1.)
    def cold_q(q):
        a=(K*K+M*M*q*q)/(2*K*q)
        return quad(F,a,E_HI,args=(q,),epsabs=2e-14,epsrel=2e-11,limit=120)[0]
    pref=G/(2*math.pi**2)*M**3/(2*K)
    d=pref*quad(lambda x:cold_q(math.exp(x))*math.exp(x),math.log(qlo),math.log(cut),
                epsabs=2e-16,epsrel=2e-10,limit=120)[0]
    def cold_p(p):
        if p<=0:return 0.
        E=math.hypot(p,M)
        top=min(1.,(cut/f-E)/p)
        if top<=-1:return 0.
        if top>1:raise ArithmeticError('Angular bound')
        A=quad(lambda x:F(E,f*(E+p*x)),-1.,top,epsabs=2e-14,epsrel=2e-11,limit=120)[0]
        return p*p*M/E*A/2
    E_cut=cut/f
    p_threshold=abs(E_cut*E_cut-M*M)/(2*E_cut)
    opts=dict(epsabs=2e-16,epsrel=2e-10,limit=120)
    a=G/(2*math.pi**2)*quad(cold_p,0.,P_HI,points=[p_threshold] if 0<p_threshold<P_HI else None,**opts)[0]
    if abs(d/a-1)>3e-8:
        raise ArithmeticError('Independent physical coordinate Jacobians failed')
    return dict(m_over_parent=m/M,cut=cut,direct_q_support=[qlo,qhi],direct_q_E=d,parent_p_angle=a,relative_difference=d/a-1.)


def run():
    return dict(scope='Vacuum two-body geometry and initial forward source per same prescribed rest width only. No time evolution; no assumption about a physical near-threshold width.',
          cases=[dict(empty=integrate(M*r,CUT,False),seeded=integrate(M*r,CUT,True)) for r in (0.,.1,.5,.9,.99)])


if __name__=='__main__':
   argparse.ArgumentParser(description=__doc__).parse_args()
   print(json.dumps(run(),indent=2,allow_nan=False))
