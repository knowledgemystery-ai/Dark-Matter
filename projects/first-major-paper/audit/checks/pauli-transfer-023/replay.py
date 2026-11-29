"""Scoped replay of the optional artificial transfer helper (not a physical solver).
Pass paths to the pinned source files, or the verified extracted sections.
"""
import argparse, json, math
from pathlib import Path
import numpy as np
import scipy
from scipy.special import roots_legendre, xlogy


def extract(path, start, end, expected_len, expected_fnv):
    s=Path(path).read_text()
    if not s.startswith(start):
        s=s[s.index(start):s.index(end)]
    b=s.encode('utf-8');h=2166136261
    for c in b:h=((h^c)*16777619)&0xffffffff
    assert (len(b),format(h,'08x'))==(expected_len,expected_fnv)
    return s


def load(parent,pauli,variant):
    ns=dict(np=np,math=math,roots_legendre=roots_legendre,xlogy=xlogy)
    exec(compile(parent,'parent_q_remap-extracted','exec'),ns)
    if variant != "original":
        pauli=pauli.replace('remaining<=1e-13*max(1,particles)','remaining<=0.').replace('remaining>1e-11*max(1,particles)','remaining>1e-11*particles')
    if variant in ("relative_only", "relative_and_zero"):
        pauli=pauli.replace('scale=max(1.,old_energy)','scale=old_energy').replace('tolerance*max(1.,old_particles)','tolerance*old_particles')
    if variant == "relative_and_zero":
        pauli=pauli.replace('<=1e-16','<=0.')
    exec(compile(pauli,'pauli_energy_bounds-extracted','exec'),ns)
    return ns


def oracle(old,new,f):
    # Unit scale, x=1. Analytic q^2 sqrt(q^2+1) primitive.
    from itertools import product
    k=4/(6*math.pi**2)
    p=lambda q:(q*(2*q*q+1)*math.hypot(q,1)-math.asinh(q))/8
    a=np.asarray(old);b=np.asarray(new);f=np.asarray(f)
    C=k*np.diff(b**3)
    e=np.array([3*(p(v)-p(u))/(v**3-u**3) for u,v in zip(b[:-1],b[1:])])
    N=k*np.dot(np.diff(a**3),f)
    E=3*k*sum(fi*(p(v)-p(u)) for fi,u,v in zip(f,a[:-1],a[1:]))
    vals=[]
    for j in range(len(C)):
        for bits in product((0,1),repeat=len(C)-1):
            alloc=np.zeros(len(C))
            for i,bit in zip((i for i in range(len(C)) if i!=j),bits):alloc[i]=bit*C[i]
            alloc[j]=N-sum(alloc)
            if -1e-13*N<=alloc[j]<=C[j]+1e-13*N:vals.append(float(alloc@e))
    return dict(N=float(N),E=float(E),lo=min(vals),hi=max(vals),feasible=bool(min(vals)<=E<=max(vals)))


def main():
    ap=argparse.ArgumentParser();ap.add_argument('parent');ap.add_argument('pauli');args=ap.parse_args()
    p=extract(args.parent,'def edges_checked','def thermal_shell_averages',2297,'e6403c31')
    a=extract(args.pauli,'def shell_capacities_and_energy','def run()',4259,'85e68da3')
    cases={'infeasible':([0.,1.,2.],[0.,.5,1.5,2.],[1.,0.]),'feasible':([0.,1.,2.,3.],[0.,.5,1.5,2.5,3.],[.6,.2,.4])}
    out={'numpy':np.__version__,'scipy':scipy.__version__,'source_sections_fnv1a':['e6403c31','85e68da3'],'cases':{}}
    for name,(old,new,f) in cases.items():
        ref=oracle(old,new,f); rows=[]
        for variant in ("original","extrema_only","relative_only","relative_and_zero"):
            ns=load(p,a,variant)
            for s in (1.,1e-3,1e-5,1e-8):
                o=np.asarray(old)*s;n=np.asarray(new)*s
                try:
                    r=ns['repair_energy_by_bounded_transfer'](o,n,np.array(f),s)
                    row={'status':'returned','relative_energy_error':r['relative_energy_error'],'raw_relative_energy_error':r['raw_remap_relative_energy_error'],'shifted_fraction':r['shifted_particles_fraction'],'relative_number_error':r['number_error']/(ref['N']*s**3),'f':r['corrected_occupations'].tolist(),'reported_interval_relative_to_true_E':[r['feasible_energy_interval'][k]/(ref['E']*s**4) for k in ('minimum_energy','maximum_energy')]}
                except Exception as e:row={'status':'rejected','exception':type(e).__name__,'message':str(e)}
                rows.append({'variant':variant,'scale':s,**row})
        out['cases'][name]={'oracle':ref,'rows':rows}
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
