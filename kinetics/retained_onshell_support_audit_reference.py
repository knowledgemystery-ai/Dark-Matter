"""Kinematic on-shell reachability on two finite momentum supports."""
import argparse,json
from pathlib import Path
from fractions import Fraction
import numpy as np

from continuum_dark_normal_capacity_reference import rule
from joint_prompt_two_moment_evolution_reference import Collision
from joint_visible_heavy_adiabatic_reference import snapshot_functions
from three_species_decay_onsager_reference import M,m,mp


def _positive_float(x, name, allow_zero=False):
    x=float(x)
    if not np.isfinite(x) or x<0 or (not allow_zero and x==0):
        raise ValueError("Invalid "+name)
    return Fraction.from_float(x)


def minimum_incident(mass,partner,pmax):
    """Smallest incident p that can reach parent M with a bounded partner."""
    u=_positive_float(mass,"incident mass")
    v=_positive_float(partner,"partner mass")
    p=_positive_float(pmax,"partner cap",allow_zero=True)
    parent=_positive_float(M,"parent mass")
    if parent<=u+v:
        raise ValueError("Parent must be above the two-body threshold")
    C=(parent**2-u**2-v**2)/2
    root2=C*C-(u*v)**2
    # Exact sign and magnitude on the represented inputs at the rest boundary.
    numerator=root2-(u*p)**2
    if numerator<=0:
        return 0.
    E=np.hypot(float(v),float(p))
    root=np.sqrt(float(root2))
    denom=float(C)*float(p)+E*root
    value=float(numerator)/denom
    if not np.isfinite(value) or value<=0:
        raise ArithmeticError("Unrepresentable positive on-shell momentum floor")
    return value


def pair_mask(edges):
    """Positive-measure kinematic support, not quadrature coverage.

    Compare squared invariant bounds exactly for the binary64 input edges
    and masses.  This is an audit of the support; it does not replace the
    collision quadrature or prove that it resolves an arbitrarily thin cell.
    """
    e=np.asarray(edges,dtype=float)
    if (e.ndim!=1 or len(e)<2 or not np.all(np.isfinite(e)) or
            e[0]<0 or not np.all(e[1:]>e[:-1])):
        raise ValueError("Expected finite strictly increasing nonnegative edges")
    p=[Fraction.from_float(float(x)) for x in e]
    u,v=map(Fraction.from_float,(float(mp),float(m)))
    C=(Fraction.from_float(float(M))**2-u*u-v*v)/2
    A=[x*x+u*u for x in p]
    B=[x*x+v*v for x in p]
    out=np.zeros((len(p)-1,len(p)-1),dtype=bool)
    for i,(a,b) in enumerate(zip(p,p[1:])):
        for j,(c,d) in enumerate(zip(p,p[1:])):
            # Maximum at opposite directions and both upper endpoints.
            t=C-b*d
            if t>0 and A[i+1]*B[j+1]<=t*t:
                continue
            # Minimum at equal rapidity if intervals overlap; otherwise at
            # the two nearest rapidity endpoints, with parallel directions.
            if a*v>d*u:
                t=C+a*d
                if A[i]*B[j+1]>=t*t:
                    continue
            elif c*u>b*v:
                t=C+b*c
                if A[i+1]*B[j]>=t*t:
                    continue
            out[i,j]=True
    return out


def shell_fraction(snap,b,physical_cut,j,order=28):
    p=np.array(snap["lab_momentum_edges_GeV"])
    phi,_,chi,_=snapshot_functions(snap)
    m0,f=(mp,phi) if j==0 else (m,chi)
    x,w=rule(order)
    def integral(a,e):
        e=np.maximum(e,a)
        q=(a[:,None]*(1-x)+e[:,None]*(1+x))/2
        w0=q*q*w*(e-a)[:,None]/2
        E=np.hypot(q,m0)
        E_live=np.hypot(q/b,m0)
        KE=(q/b)**2/(E_live+m0)
        f0=f(E)
        return np.array([np.sum(w0*f0),np.sum(w0*f0*KE)])
    return integral(p[:-1],np.minimum(p[1:],physical_cut*b))/integral(p[:-1],p[1:])


def audit(snap,original_boundaries,extras=()):
    q=np.array(snap["lab_momentum_edges_GeV"])
    out=[]
    for b in (1.,1.5,2.5,3.6,4.,5.,7.,8.):
        e=q/b
        mask=pair_mask(e)
        coll=Collision(e)
        sampled=np.zeros_like(mask)
        sampled[coll.I,coll.J]=True
        assert np.all(mask[sampled]),"quadrature admitted forbidden support"
        fp=minimum_incident(mp,m,e[-1])
        fc=minimum_incident(m,mp,e[-1])
        if not mask.any(): assert len(coll.y)==0
        out.append(dict(b=b,represented_maximum_lab_p_GeV=float(e[-1]),
                        scalar_p_floor_GeV=float(fp),fermion_p_floor_GeV=float(fc),
                        scalar_q_over_TR_floor=float(fp*b*original_boundaries),
                        scalar_count_kinetic_fraction_below_floor=shell_fraction(snap,b,fp,0).tolist(),
                        fermion_count_kinetic_fraction_below_floor=shell_fraction(snap,b,fc,1).tolist(),
                        kinematically_open_pairs=int(mask.sum()),populated_quadrature_pairs=int(sampled.sum()),
                        at_least_one_pair_for_first_scalar_shell=bool(mask[0].any())))
    trace=[]
    p0=q[1]
    for U in extras:
        if U==0.: continue
        phys=U/original_boundaries
        # Required partner momentum at the first scalar bin's upper edge.
        required=minimum_incident(m,mp,p0)
        tr=minimum_incident(mp,m,phys)
        trace.append(dict(upper_q_over_TR=U,floor_q_over_TR=float(tr*original_boundaries),
                          required_q_partner_for_first_scalar_bin_upper_edge=float(required*original_boundaries)))
    return dict(rows=out,tail_requirement_trace_at_snapshot=trace)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("run");p.add_argument("shape")
    a=p.parse_args()
    r=json.loads(Path(a.run).read_text())["rows"][-1]
    s=json.loads(Path(a.shape).read_text())["snapshots"][-1]
    print(json.dumps(audit(s,r["final_a"]/r["initial_visible_T_GeV"],(16,32,64,128)),indent=2,allow_nan=False))
