"""Reduce the exact seeded fixed-bath benchmark traces without imposing a saturation fit."""
import argparse
import gzip
from hashlib import sha256
import json
from math import fsum, isfinite
from pathlib import Path

import numpy as np

from one_to_two_partial_burst_control import GRIDS, STOCK, TIMES, XIS, daughter_seed, kernel

AGE=(.01,.03,.06)
NUMBER_DRIFT_SCREEN=.05
BASELINE_REPLAY_LIMIT=2e-6


def read(p):
    b=p.read_bytes()
    z=gzip.decompress(b) if p.suffix=='.gz' else b
    return json.loads(z),sha256(z).hexdigest()


def rel(a,b):
    return abs(a-b)/max(abs(a),abs(b),1e-100)


def load_case(root,g,j,tight,packs):
    f=root/(f'grid{g}'+('-tight' if tight else '')+f'-seed{j}.json'+('.gz' if packs else ''))
    a,digest=read(f)
    n=GRIDS[g][0]
    if (a['grid']!=list(GRIDS[g]) or a['grid_index']!=g or a['source_sha256']!=STOCK
            or len(a['q_edges'])!=n+1 or any(u>=v for u,v in zip(a['q_edges'][:-1],a['q_edges'][1:],strict=True))):
        raise ArithmeticError('Bad stocked source or bin geometry')
    for bose,row in zip((True,False),a['cases'],strict=True):
        if (row['xi']!=XIS[j] or row['stimulated'] is not bose or row['tight'] is not tight
                or [q['time'] for q in row['times']]!=list(TIMES)
                or len(row['terminal_bose_occupation'])!=n or len(row['terminal_daughter_occupation'])!=n):
            raise ArithmeticError('Incomplete, wrong seed, or mismatched solver trace')
        for v in row['times']:
            x,y=(v[k] for k in ('n_generated','n_daughter_increment'))
            if not (isfinite(x) and isfinite(y) and x>=-1e-14 and
                    abs(x-y)==v['absolute_pair_defect']<=2e-7*max(abs(x),1e-10)
                    and -1e-12<=v['n_below_q_0p1']<=x+1e-12):
                raise ArithmeticError('Saved daughter increment balance or generated scalar occupancy failed')
    return f.name,a,digest


def report_normalized(on,off,base,hypothesis):
    y=on['n_generated']; z=off['n_generated']; ref=base['n_generated']
    if min(y,z,ref)<=0: raise ArithmeticError('Require a positive finite-time generated amount')
    return dict(n_phi_T3=y,no_stimulation_n_phi_T3=z,finite_age_over_empty_on=y/ref,
                conjectured_late_ratio=hypothesis,absolute_ratio_residual=y/ref-hypothesis,
                finite_age_amplification=y/z,cold_fraction=on['n_below_q_0p1']/y,
                phi_mean_q=on['mean_q'],net_rate_times_age_over_number=on['net_number_rate']*on['time']/y)


def terminal_energy(k,case):
    fp=np.asarray(case['terminal_bose_occupation'])
    fc=np.asarray(case['terminal_daughter_occupation'])
    y=np.r_[fp,fc]
    stim=case['stimulated']
    w=np.r_[k.avg_q*k.phi_volume,k.avg_q*k.chi_volume]
    dot=k.rhs(TIMES[-1],y,stim)
    re=[]
    gross=[]
    mismatch=[]
    for ip,ic,r in k.event_gain_loss(y,stim):
        d=k.parentE*r
        re.append(float(np.sum(d)))
        gross.append(float(np.sum(abs(d))))
        mismatch.append(float(np.sum((k.avg_q[ip]+k.avg_q[ic]-k.parentE)*r)))
    on=float(np.dot(dot,w))
    expected=fsum(re)
    den=max(fsum(gross),1e-100)
    measured=on-expected
    predicted=fsum(mismatch)
    q=abs(measured-predicted)/den
    n=float(np.dot(fp,k.phi_volume))
    last=case['times'][-1]
    if q>2e-13 or rel(n,last['n_generated'])>2e-13:
        raise ArithmeticError('Independent shell/deposited-subevent discrepancy attribution must close')
    return dict(stimulated=stim,
                scalar_energy_T4=float(np.dot(fp,w[:k.nq])),
                daughter_incremental_energy_T4=float(np.dot(fc-daughter_seed(k,case['xi']),w[k.nq:])),
                total_daughter_energy_rate=on,independently_summed_parent_event_energy_rate=expected,
                measured_deposition_minus_event_rate=measured,
                independently_reconstructed_deposition_defect=predicted,
                deposition_defect_relative_to_gross_event_energy=measured/den,
                reconstruction_relative_gross_error=q)


def run(root,packs=False):
    files={}; grid=[]
    for g in range(3):
        cases=[]
        for j in range(len(XIS)):
            f,z,d=load_case(root,g,j,False,packs)
            cases.append(z);files[f.removesuffix('.gz')]=d
        grid.append(cases)
    tight={}
    for j in (0,3,4):
        f,z,d=load_case(root,2,j,True,packs);tight[j]=z
        files[f.removesuffix('.gz')]=d

    base_checks=[]
    energy=[]
    for g,cases in enumerate(grid):
        k=kernel(g)
        energy.append([list(map(lambda r: terminal_energy(k,r),c['cases'])) for c in cases])
        old=k.evolve(True,.03)['final']['nphi_over_T3']
        n=cases[0]['cases'][0]['times'][TIMES.index(.03)]['n_generated']
        delta=rel(old,n)
        if delta>BASELINE_REPLAY_LIMIT:
            raise ArithmeticError('Seed-zero stock parity at .03 failed')
        base_checks.append(dict(grid_index=g,untouched_stock_n=old,extended_seed_zero_n=n,relative_error=delta))

    rows=[]
    for j,xi in enumerate(XIS):
        h=1-xi**3
        a=[]
        for age in AGE:
            s=TIMES.index(age)
            g=[report_normalized(*[x[j]['cases'][k]['times'][s] for k in (0,1)],
                                 x[0]['cases'][0]['times'][s],h) for x in grid]
            vals=[r['finite_age_over_empty_on'] for r in g]
            counts=[r['n_phi_T3'] for r in g]
            est=rel(min(vals),max(vals))
            raw=rel(min(counts),max(counts))
            a.append(dict(age=age,by_grid=g,paired_relative_ratio_spread=est,
                          paired_relative_number_spread=raw,
                          observed_number_and_ratio_agree_at_5pct=max(est,raw)<NUMBER_DRIFT_SCREEN))
        T=[]
        if j in tight:
            old=grid[2][j]['cases']; new=tight[j]['cases']
            for t in AGE:
                s=TIMES.index(t); ds=[]
                for A,B in zip(old,new,strict=True):
                    ds.append(rel(A['times'][s]['n_generated'],B['times'][s]['n_generated']))
                T.append(dict(age=t,ordinary_tight_relative_on_off=ds))
        rows.append(dict(xi=xi,nominal_seed_yield_scaling=h,finite_time=a,finest_time_step_check=T,
                         terminal_energy_by_grid=[e[j] for e in energy]))
    return dict(scope='Finite fixed-bath laboratory initial-value response with only daughter seed changed. Scaling shown as a late parametric comparator, not fitted. No expansion, full plasma or physical transfer.',
                source_sha256=STOCK,complete_raw_case_sha256=files,
                pair_increment_conservation_tolerance=2e-7,number_drift_screen=NUMBER_DRIFT_SCREEN,
                stock_empty_seed_replay_checks=base_checks,projections=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('--packed',action='store_true')
    cfg=p.parse_args()
    print(json.dumps(run(cfg.root,cfg.packed),indent=2,allow_nan=False))
