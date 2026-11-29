import importlib.util, numpy as np, mpmath as mp, json
import pauli_energy_bounds as fixed
spec=importlib.util.spec_from_file_location('old_pauli','old_pauli.py'); old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
mp.mp.dps=80
p=lambda q: (q*(2*q*q+1)*mp.sqrt(q*q+1)-mp.asinh(q))/8
m=[3*(p(mp.mpf(i+1))-p(mp.mpf(i)))/((i+1)**3-i**3) for i in range(3)]
rows=[]
for st in ['1','1e-5','1e-8']:
    s=mp.mpf(st);sc=float(s);q=sc*np.array([0.,1.,2.,3.]);cap,E=fixed.shell_capacities_and_energy(q,sc)
    c=[2*s**3*((i+1)**3-i**3)/(3*mp.pi**2) for i in range(3)]
    er=[s*x for x in m]; C=sum(c)
    for frac in ['0.37','0.9','1']:
        f=mp.mpf(frac);N=C*f
        # Exact vertex enumeration: at most one partially occupied cell.
        from itertools import product
        vals=[]
        for j in range(3):
            for bits in product([0,1],repeat=2):
                a=[mp.mpf(0)]*3
                for i,b in zip([i for i in range(3) if i!=j],bits):a[i]=b*c[i]
                a[j]=N-sum(a)
                if -mp.mpf('1e-70')*C<=a[j]<=c[j]+mp.mpf('1e-70')*C: vals.append(sum(x*y for x,y in zip(a,er)))
        lo,hi=float(min(vals)),float(max(vals))
        n=float(cap.sum())*float(f);b=old.feasible_energy_interval(q,sc,n);a=fixed.feasible_energy_interval(q,sc,n)
        rows.append(dict(scale=st,fraction=frac,reference=[lo,hi],before=[b['minimum_energy'],b['maximum_energy']],after=[a['minimum_energy'],a['maximum_energy']],relative_after_max=max(abs(a['minimum_energy']/lo-1),abs(a['maximum_energy']/hi-1))))
print(json.dumps(rows,indent=2));print('maximum relative deviation',max(x['relative_after_max'] for x in rows));print('mpmath',mp.__version__);print('normalized shell means',[float(x) for x in m]);open('pauli_oracle.json','w').write(json.dumps(rows,indent=2)+'\n')
