"""Native schedule regression, with real pinned lattice dynamics; pytest."""
import copy
import json
from pathlib import Path
import numpy as np
import pytest
from scipy.special import ellipk

# Local exact pinned modules. In the source branch use native names.
import early_pole_coherent_phase_mixing_reference as comparator
import early_pole_coherent_quartic_lattice_reference as lattice

CASES=[(.05,.01),(.025,.01),(.05,.1)]
@pytest.fixture(scope='module',params=CASES)
def native(request):
    dt,mod=request.param
    return lattice.run(4096,dt,330.,1e-6,256,modulation=mod)

@pytest.mark.parametrize('mutation',[
    'initial_only','missing_interior','missing_early','missing_tail','duplicate',
    'reverse','off_grid','wrong_declared_end','wrong_dt','nan_time','nan_proxy',
    'inf_hard','zero_modulation','nan_modulation','short_declared_end',
    'nonfinite_dt','negative_dt','nonfinite_end','missing_metadata',
])
def test_reject_invalid_receipt(native,mutation):
    s=copy.deepcopy(native)
    r=s['rows']
    if mutation=='initial_only':s['rows']=r[:1]
    elif mutation=='missing_interior':r.pop(40)
    elif mutation=='missing_early':r.pop(3)
    elif mutation=='missing_tail':r.pop()
    elif mutation=='duplicate':r.insert(3,copy.deepcopy(r[3]))
    elif mutation=='reverse':r.reverse()
    elif mutation=='off_grid':r[2]['t_in_Omega_units']+=s['dt']/2
    elif mutation=='wrong_declared_end':s['requested_time']+=10
    elif mutation=='wrong_dt':s['dt']*=2
    elif mutation=='nan_time':r[2]['t_in_Omega_units']=float('nan')
    elif mutation=='nan_proxy':r[2]['inhomogeneous_energy_fraction']=float('nan')
    elif mutation=='inf_hard':r[2]['quadratic_k_ge_point6_energy_fraction']=float('inf')
    elif mutation=='zero_modulation':s['initial_low_mode_amplitude']=0
    elif mutation=='nan_modulation':s['initial_low_mode_amplitude']=float('nan')
    elif mutation=='short_declared_end':s['requested_time']=10
    elif mutation=='nonfinite_dt':s['dt']=float('inf')
    elif mutation=='negative_dt':s['dt']=-s['dt']
    elif mutation=='nonfinite_end':s['requested_time']=float('nan')
    elif mutation=='missing_metadata':del s['dt']
    with pytest.raises((ValueError,KeyError)):comparator.one(s)


def test_native_coverage(native):
    s=comparator.one(native)
    c=s['sample_coverage']
    assert c['samples']==89 and c['early_samples']==13
    assert c['last_sample_time']==native['rows'][-1]['t_in_Omega_units']
    assert c['represented_end']==330.
    assert c['early_sample_cutoff']==45.
    assert len(s['rows'])==89
    assert s['actual_lattice_max_K_above_cut']==max(r['quadratic_k_ge_point6_energy_fraction'] for r in native['rows'])
