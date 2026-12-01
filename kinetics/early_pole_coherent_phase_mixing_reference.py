"""Exact independent oscillators as a no-transport phase-mixing comparator."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.special import ellipj, ellipk


def sample_coverage(s):
    """Require the full native lattice save schedule, not just a finite prefix.

    This checks the declared time grid, not authenticity or convergence of
    the lattice dynamics. Maxima below refer only to saved samples.
    """
    def finite_number(value):
        return (isinstance(value,(int,float,np.integer,np.floating))
                and not isinstance(value,(bool,np.bool_)) and np.isfinite(value))

    dt=s['dt']
    end=s['requested_time']
    modulation=s['initial_low_mode_amplitude']
    period=float(2*ellipk(.5))
    if not (finite_number(modulation) and modulation>0):
        raise ValueError('Require finite positive low-mode modulation.')
    if not (finite_number(dt) and 0<dt<period and finite_number(end) and end>=45):
        raise ValueError('Require a finite native timestep and a declared run through time 45.')
    if not np.isfinite(end/dt):
        raise ValueError('Native step count is not finite.')
    nsteps=round(end/dt)
    if nsteps*dt<45:
        raise ValueError('Represented run ends before time 45.')
    rows=s['rows']
    if not isinstance(rows,list) or not rows:
        raise ValueError('Require nonempty native lattice rows.')
    for i,row in enumerate(rows):
        j=round(i*period/dt)
        time=row['t_in_Omega_units']
        if not (j<=nsteps and finite_number(time) and time==j*dt):
            raise ValueError('Missing, extra, reordered or off-grid native lattice row.')
        for key in ('inhomogeneous_energy_fraction','quadratic_k_ge_point6_energy_fraction'):
            if not finite_number(row[key]):
                raise ValueError('Nonfinite lattice diagnostic: '+key)
    if round(len(rows)*period/dt)<=nsteps:
        raise ValueError('Truncated native lattice time series.')
    early=sum(row['t_in_Omega_units']<=45 for row in rows)
    return dict(dt=float(dt),requested_time=float(end),represented_end=float(nsteps*dt),
                samples=len(rows),last_sample_time=float(rows[-1]['t_in_Omega_units']),
                early_samples=early,early_sample_cutoff=45.,
                scope='Maxima over complete declared native save schedule only; not all solver steps or a continuous-time bound.')


def one(s):
    coverage=sample_coverage(s)
    modulation=s['initial_low_mode_amplitude']
    initial=1.+modulation*np.cos(np.linspace(0,2*np.pi,16384,endpoint=False))
    energy=np.mean(initial**4)/4
    t=np.array([v['t_in_Omega_units'] for v in s['rows']])
    al=[]
    for time,row in zip(t,s['rows'],strict=True):
        sn,cn,dn,_=ellipj(initial*time,.5)
        m=np.mean(initial*cn)
        v=np.mean(-initial**2*sn*dn)
        no_grad=1-(.5*v*v+.25*m**4)/energy
        al.append(dict(time=float(time),no_gradient_zero_mode_energy_loss=float(no_grad),
                       lattice_zero_mode_apparent_loss=row['inhomogeneous_energy_fraction'],
                       lattice_quadratic_hard_fraction=row['quadratic_k_ge_point6_energy_fraction']))
    both=[x for x in al if x['time']<=45]
    err=max(abs(x['no_gradient_zero_mode_energy_loss']-x['lattice_zero_mode_apparent_loss']) for x in both)
    return dict(initial_low_modulation=modulation,early_max_proxy_disagreement=float(err),
                actual_lattice_max_K_above_cut=max(r['lattice_quadratic_hard_fraction'] for r in al),
                zero_mode_proxy_lattice_max=max(r['lattice_zero_mode_apparent_loss'] for r in al),
                no_gradient_zero_mode_proxy_max=max(r['no_gradient_zero_mode_energy_loss'] for r in al),
                sample_coverage=coverage,rows=al)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('lattices',nargs='+')
    a=p.parse_args()
    d={}
    for name in a.lattices:
        f=Path(name)
        raw=gzip.decompress(f.read_bytes()) if f.suffix=='.gz' else f.read_bytes()
        d[f.name]=one(json.loads(raw))
    print(json.dumps(d,indent=2,allow_nan=False))
