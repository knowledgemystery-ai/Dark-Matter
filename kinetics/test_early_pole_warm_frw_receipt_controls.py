"""Use actual archived receipt inputs; mutations are diagnostic controls only."""
import copy
import json
from pathlib import Path
import pytest
from early_pole_warm_frw_isobudget_comparison import summarize
from early_pole_warm_frw_strict_receipt_reference import compare

RESULTS = Path(__file__).parent / 'results'


def _read(stem):
    return json.loads((RESULTS / (stem + '-2026-11-27.json')).read_text())


def profiles():
    base = _read('early-pole-live-warm-redshift-longer')
    s72 = {k: _read('early-pole-warm-frw-strict72-' + k) for k in ('fixed', 'expands')}
    s144 = {k: _read('early-pole-live-warm-redshift-strict-' + k) for k in ('fixed', 'expands')}
    return base, s72, s144


@pytest.mark.parametrize('mode', ['iso', 'strict'])
def test_archive(mode):
    b, s, t = profiles()
    if mode == 'iso':
        got = summarize(b, s, t)
        assert got['cases']['strict72']['redshift_ppm']['warm_gain'] == pytest.approx(36.02044199757515, abs=1e-12)
        assert got['cases']['strict144']['redshift_ppm']['cold_gain'] == pytest.approx(35.899086954005455, abs=1e-12)
    else:
        got = compare(b, t)
        assert got['profile_panels'] == [72, 144]
        assert got['expanding_minus_fixed_ppm']['strict']['cold_gain'] == pytest.approx(35.899086954005455, abs=1e-12)
    json.dumps(got, allow_nan=False)


def call(mode, b, s, t):
    return summarize(b, s, t) if mode == 'iso' else compare(b, t)


@pytest.mark.parametrize('mode', ['iso', 'strict'])
@pytest.mark.parametrize('mutation', ['base-clock', 'cross-duration', 'cross-grid', 'cross-nodes',
    'cross-initial-rate', 'warm-order', 'wrong-scale', 'strict-hard-count', 'base-hard-count',
    'base-budget', 'inactive-gain', 'nonfinite-final-gap', 'fixed-trace', 'bad-split',
    'sum-less-peak', 'integer-toggle', 'float-panels'])
def test_incompatible(mode, mutation):
    b, s, t = profiles()
    docs = [b, s, t]
    if mutation == 'base-clock':
        b['fixed']['collision_clock'] = 'live-density'
    elif mutation in ('cross-duration', 'cross-grid', 'cross-nodes', 'cross-initial-rate', 'warm-order', 'wrong-scale'):
        for d in docs:
            z = d['expands']
            if mutation == 'cross-duration':
                z['duration'] *= 2
                z['final_log_scale'] *= 2
            elif mutation == 'cross-grid':
                z['grid'] = 'coarse'
            elif mutation == 'cross-nodes':
                z['initial_warm_nodes'][0] *= 2
            elif mutation == 'cross-initial-rate':
                z['arms'][1]['initial_count_rates'][0] *= 2
            elif mutation == 'warm-order':
                z['warm_order'] = 4
            elif mutation == 'wrong-scale':
                z['final_log_scale'] = 0.
    elif mutation == 'strict-hard-count':
        t['fixed']['arms'][1]['hard_count_defect'] = 1e-4
    elif mutation == 'base-hard-count':
        b['fixed']['arms'][1]['hard_count_defect'] = 1e-4
    elif mutation == 'base-budget':
        b['fixed']['arms'][1]['elastic_energy_budget'] = 5e-15
    elif mutation == 'inactive-gain':
        t['fixed']['arms'][0]['warm_gain'] = 1e-8
    elif mutation == 'nonfinite-final-gap':
        t['fixed']['arms'][1]['final_gap'] = float('nan')
    elif mutation == 'fixed-trace':
        z = t['fixed']['arms'][1]
        z['redshift_trace_integral'] = 1e-8
        z['energy_change'] = z['redshift_subtracted_defect'] + 1e-8
    elif mutation == 'bad-split':
        t['fixed']['arms'][1]['elastic_splits'] = -1
    elif mutation == 'sum-less-peak':
        t['fixed']['arms'][1]['sum_absolute_elastic_energy_defects'] = 0.
    elif mutation == 'integer-toggle':
        t['fixed']['arms'][1]['warm_active'] = 1
    elif mutation == 'float-panels':
        t['fixed']['panels'] = 144.
    with pytest.raises(ValueError):
        call(mode, b, s, t)


@pytest.mark.parametrize('mutation', ['extra-arm', 'nan-entropy', 'nan-energy', 'nonpositive-active', 'strict-clock', 'nan-peak'])
@pytest.mark.parametrize('mode', ['iso', 'strict'])
def test_further_adverse(mode, mutation):
    b, s, t = profiles()
    if mutation == 'extra-arm':
        for d in (b, s, t):
            d['fixed']['arms'].append(copy.deepcopy(d['fixed']['arms'][1]))
    elif mutation == 'nan-entropy':
        t['fixed']['arms'][1]['entropy_defect'] = float('nan')
    elif mutation == 'nan-energy':
        t['fixed']['arms'][1]['redshift_subtracted_defect'] = float('nan')
    elif mutation == 'nonpositive-active':
        t['expands']['arms'][1]['warm_gain'] = -1.
    elif mutation == 'strict-clock':
        t['fixed']['collision_clock'] = 'initial-density'
    elif mutation == 'nan-peak':
        t['fixed']['arms'][1]['peak_abs_elastic_energy_defect'] = float('nan')
    with pytest.raises(ValueError):
        call(mode, b, s, t)


@pytest.mark.parametrize('mode', ['iso', 'strict'])
def test_explicit_default_clock(mode):
    b, s, t = profiles()
    expected = call(mode, b, s, t)
    for d in (b, s, t):
        for shape in ('fixed', 'expands'):
            d[shape]['collision_clock'] = 'radiation'
    assert call(mode, b, s, t) == expected
