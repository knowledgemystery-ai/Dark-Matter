"""Validate represented controls of the short radiation-clock FRW receipts.

This cannot establish bundle or solver provenance absent from historical receipts.
"""
import math


def _finite(x):
    return type(x) in (int, float) and math.isfinite(x)


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def ppm(numerator, denominator):
    result = 1e6 * (numerator / denominator - 1.)
    _require(math.isfinite(result), 'Nonfinite relative comparison.')
    return result


def validate_profiles(profiles):
    """Each tuple is (receipt mapping, expected panel count, strict budget flag)."""
    common_ref = None
    arm_refs = [None, None]
    for docs, panels, strict in profiles:
        for shape, expands in (('fixed', False), ('expands', True)):
            d = docs[shape]
            _require(d['expands'] is expands and type(d['panels']) is int
                     and d['panels'] == panels and panels > 0, 'Invalid background or panel count.')
            # The producer omits this key only for its default radiation clock.
            _require(d.get('collision_clock', 'radiation') == 'radiation', 'Nonradiation collision clock.')
            duration = d['duration']
            nodes = d['initial_warm_nodes']
            _require(_finite(duration) and duration > 0 and _finite(d['final_log_scale'])
                     and d['final_log_scale'] == (duration if expands else 0.), 'Invalid duration or scale.')
            _require(isinstance(nodes, list) and bool(nodes)
                     and all(_finite(q) and q > 0 for q in nodes), 'Invalid warm nodes.')
            common = (d['projection'], d['grid'], duration, nodes, d.get('warm_order'))
            if common_ref is None:
                common_ref = common
            _require(common == common_ref, 'Mismatched cross-background physical controls.')
            _require(isinstance(d['arms'], list) and len(d['arms']) == 2, 'Require exactly two marker arms.')
            for ix, z in enumerate(d['arms']):
                _require(z['warm_active'] is bool(ix), 'Invalid marker toggle.')
                rates = z['initial_count_rates']
                _require(isinstance(rates, list) and len(rates) == 2
                         and all(_finite(r) and r >= 0 for r in rates), 'Invalid initial count rates.')
                fields = ('initial_gap', 'final_gap', 'cold_gain', 'warm_gain', 'hard_count_defect',
                          'redshift_trace_integral', 'collision_work', 'energy_change',
                          'redshift_subtracted_defect', 'entropy_defect', 'maximum_decay_work')
                _require(all(_finite(z[k]) for k in fields), 'Nonfinite receipt diagnostic.')
                ref = (rates, z['initial_gap'])
                if arm_refs[ix] is None:
                    arm_refs[ix] = ref
                _require(ref == arm_refs[ix], 'Mismatched initial marker input.')
                _require((z['cold_gain'] > 0 and z['warm_gain'] > 0) if ix else z['warm_gain'] == 0.,
                         'Invalid marker growth for comparison.')
                _require(expands or z['redshift_trace_integral'] == 0., 'Fixed background has nonzero redshift trace.')
                _require(math.isclose(z['energy_change'] - z['redshift_trace_integral'],
                                      z['redshift_subtracted_defect'], rel_tol=0., abs_tol=2e-22),
                         'Inconsistent energy receipt.')
                _require(abs(z['redshift_subtracted_defect']) < 3e-12
                         and abs(z['entropy_defect']) < 3e-11 and abs(z['hard_count_defect']) < 3e-12,
                         'Terminal conservation gate failed.')
                _require(type(z['elastic_splits']) is int and z['elastic_splits'] >= 0,
                         'Invalid elastic split count.')
                budget_fields = ('elastic_energy_budget', 'peak_abs_elastic_energy_defect',
                                 'sum_absolute_elastic_energy_defects')
                if strict:
                    _require(all(_finite(z[k]) for k in budget_fields)
                             and z['elastic_energy_budget'] == 5e-15
                             and 0. <= z['peak_abs_elastic_energy_defect'] < z['elastic_energy_budget']
                             and z['sum_absolute_elastic_energy_defects'] >= z['peak_abs_elastic_energy_defect'],
                             'Invalid local budget ledger.')
                else:
                    _require(not any(k in z for k in budget_fields), 'Base profile is not unbudgeted.')
