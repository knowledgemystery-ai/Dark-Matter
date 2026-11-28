"""Exact convex closure of a finite two-parameter held profile class."""
from itertools import combinations
from fractions import Fraction as F
from math import inf,nextafter


def close(rows):
    # Input a*u+b*s+c>0. The nominal point (1,0) must be strict, so
    # the reported closed polygon is only its boundary-inclusive closure.
    if any(a+c<=0 for _,a,b,c in rows):
        raise ArithmeticError('Nominal affine profile is not a common strict point')
    q=[(a,b,c) for _,a,b,c in rows if a or b]
    rays=[(sgn*b,-sgn*a) for a,b,_ in q for sgn in (-1,1)]
    if not rays or any(all(a*u+b*s>=0 for a,b,_ in q) for u,s in rays):
        raise ArithmeticError('Unbounded or unresolved affine-profile closure')
    vertices={}
    for (x,a,b,c),(y,d,e,f) in combinations(rows,2):
        z=a*e-b*d
        if not z:
            continue
        u=(b*f-c*e)/z
        s=(c*d-a*f)/z
        if any(g*u+h*s+k<0 for _,g,h,k in rows):
            continue
        vertices[(u,s)]=[m for m,g,h,k in rows if g*u+h*s+k==0]
    if len(vertices)<3:
        raise ArithmeticError('Need a full-dimensional finite observed profile region')

    def span(axis):
        r=[(u,s) for u,s in vertices]
        return [float(f(r,key=lambda v:v[axis])[axis]) for f in (min,max)]

    def theta(value):
        return dict(u=str(value[0]),s=str(value[1]),u_decimal=float(value[0]),s_decimal=float(value[1]),
                    active_exact_constraints=vertices[value])

    def slice_interval(terms):
        hi=[-g/a for a,g in terms if a<0]
        lo=[-g/a for a,g in terms if a>0]
        if not lo or not hi or max(lo)>=min(hi):
            raise ArithmeticError('Expected each nominal exact slice to be finite and strict')
        return [nextafter(float(max(lo)),inf),nextafter(float(min(hi)),-inf)]

    return dict(closure_anchor_scale_projection=span(0),closure_slope_projection=span(1),
                strict_s_at_unit_u=slice_interval([(b,a+c) for _,a,b,c in rows]),
                strict_u_at_zero_s=slice_interval([(a,c) for _,a,b,c in rows]),
                closure_vertices=[theta(x) for x in sorted(vertices)],
                note='Boundary vertices are closure only; verify every strict affine inequality before classifying an interior point.')
