"""Optimize a linear held-sign functional on a balanced relative-bin box."""
from fractions import Fraction as F
from itertools import product


def loss_envelope(a, w):
    """Minimize a*x over -1<=x_i<=1 and sum(w_i*x_i)=0, all exact."""
    if len(a) != len(w) or not w or any(t <= 0 for t in w):
        raise ValueError('One positive exact mass per coefficient is required')
    if any(not isinstance(t, F) for t in (*a, *w)):
        raise TypeError('Use fractions for every input')
    order=sorted(range(len(w)), key=lambda j:(a[j]/w[j],j))
    arm=[F(-1)]*len(w)
    rem=sum(w)/2
    tau=None
    for j in order:
        if not rem:
            break
        m=min(rem,w[j])
        arm[j]+=2*m/w[j]
        rem-=m
        tau=a[j]/w[j]
    if rem or sum(wi*xi for wi,xi in zip(w,arm,strict=True)):
        raise ArithmeticError('Exact conserved mass did not close')
    signed=sum(ai*xi for ai,xi in zip(a,arm,strict=True))
    exact_dual=-sum(abs(ai-tau*wi) for ai,wi in zip(a,w,strict=True))
    if exact_dual!=signed or signed>0:
        raise ArithmeticError('Missing exact balanced-box dual certificate')
    return -signed,arm,tau


def independent_vertex_loss(a,w):
    """Independent small-dimension oracle: enumerate a pivot plus all other signs."""
    if not 1<=len(w)<=8 or len(a)!=len(w) or min(w)<=0:
        raise ValueError('Oracle only supports one to eight positive masses')
    costs=[]
    for i in range(len(w)):
        js=[j for j in range(len(w)) if i!=j]
        for signs in product((-1,1),repeat=len(js)):
            x=-sum(w[j]*s for j,s in zip(js,signs,strict=True))/w[i]
            if -1<=x<=1:
                costs.append(a[i]*x+sum(a[j]*s for j,s in zip(js,signs,strict=True)))
    if not costs:
        raise ArithmeticError('No balanced-box vertex found')
    return -min(costs)
