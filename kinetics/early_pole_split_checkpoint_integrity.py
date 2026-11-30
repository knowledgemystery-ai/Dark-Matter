"""Integrity contract for the pinned cold screened split checkpoint, not a physics test."""
import hashlib
import json
import math


def payload_digest(payload):
    body = {k: v for k, v in payload.items() if k != 'payload_sha256'}
    return hashlib.sha256(json.dumps(body, sort_keys=True, separators=(',', ':'),
                                     allow_nan=False).encode('utf-8')).hexdigest()


def seal(payload):
    return dict(payload, payload_sha256=payload_digest(payload))


def verify_payload(payload):
    if not isinstance(payload, dict) or not isinstance(payload.get('physics'), dict):
        raise ValueError('invalid split checkpoint object')
    if type(payload['physics'].get('format')) is not int or payload['physics']['format'] != 2:
        raise ValueError('unsupported split checkpoint format; restart from the same inputs')
    if payload.get('payload_sha256') != payload_digest(payload):
        raise ValueError('split checkpoint payload checksum mismatch')


def number(x):
    try:
        return type(x) in (int, float) and math.isfinite(x)
    except OverflowError:
        return False


def vector(x, n=None):
    return isinstance(x, list) and (n is None or len(x) == n) and all(map(number, x))


def finite_tree(x):
    if isinstance(x, dict):
        return all(finite_tree(v) for v in x.values())
    if isinstance(x, list):
        return all(finite_tree(v) for v in x)
    return x is None or isinstance(x, str) or type(x) is bool or number(x)


def validate_records(old, *, count, duration, weights, boundaries, elastic, active, snapshots,
                     compton, conversion, outer_order, screening_update, n, hard_cells,
                     species_count, state_size):
    """Validate parsed JSON types and producer-specific ledger/snapshot schedule."""
    def require(ok):
        if not ok:
            raise ValueError('invalid split checkpoint state or diagnostic schema')

    verify_payload(old)
    start = old.get('steps_done')
    require(type(start) is int and 1 <= start <= count)
    require(vector(old.get('state'), state_size) and vector(old.get('states'), start + 1))
    calls = old.get('slow_calls')
    require(type(calls) is int and calls >= start * (1 if outer_order == 'elastic-slow-elastic' else 2))
    controls, updates, pictures = (old.get(k) for k in ('controls', 'updates', 'pictures'))
    require(isinstance(controls, list) and len(controls) == (start if elastic else 0))
    require(isinstance(updates, list) and len(updates) == (start if active else 0))
    require(isinstance(pictures, list))
    unit = duration / (sum(weights) if weights is not None else count)
    for i, row in enumerate(controls):
        h = unit if weights is None else weights[i] * unit
        require(isinstance(row, dict) and finite_tree(row))
        require(all(number(row.get(k)) for k in ('h', 'rho_drift', 'entropy_gain')) and row['h'] == h)
        if outer_order == 'elastic-slow-elastic':
            parts = row.get('elastic_substeps')
            require(isinstance(parts, list) and len(parts) == 2)
            for part in parts:
                require(isinstance(part, dict) and all(number(part.get(k)) for k in ('h', 'rho_drift', 'entropy_gain'))
                        and part['h'] == h / 2)
        else:
            require(vector(row.get('history')) and bool(row['history']) and vector(row.get('count_drift'), species_count - 1)
                    and number(row.get('entropy_lower_bound')))
    for row in updates:
        require(isinstance(row, dict) and finite_tree(row) and row.get('mode') == screening_update)
        require(all(number(row.get(k)) for k in ('fractional_mD2_change',
                    'max_response_change_over_initial_mD2', 'soft_packet_mean_ratio')))
        require(vector(row.get('response_phases'), 8) and vector(row.get('soft_packet_ratio_quantiles'), 5))
        delta = row.get('response_delta_over_initial_mD2')
        require(isinstance(delta, list) and len(delta) == 8 and all(vector(v) and bool(v) for v in delta))
    expected = sorted({0, *(k for k in (1, 2, 4, 8, count//4, count//2, 3*count//4, count)
                             if 0 < k <= start)}) if snapshots else []
    require(len(pictures) == len(expected))
    for row, k in zip(pictures, expected):
        require(isinstance(row, dict) and type(row.get('step')) is int and row['step'] == k)
        exposure = duration*k/count if weights is None else float(boundaries[k])
        require(number(row.get('exposure')) and row['exposure'] == exposure)
        require(vector(row.get('cold_bins'), n) and vector(row.get('instantaneous_source_by_q'), n)
                and vector(row.get('charged_and_photon_counts'), species_count))
        for field in ('hard_logits', 'hard_moments'):
            v = row.get(field)
            require(isinstance(v, list) and len(v) == hard_cells and all(vector(a, 2) for a in v))
    cr, vr = old.get('compton_reject'), old.get('conversion_reject')
    # Nonnegative maxima of subset/total positive weights; tiny excess over one
    # can be a floating reduction artifact. Do not clamp recorded diagnostics.
    def fraction(x):
        return number(x) and 0 <= x <= 1 + 8*math.ulp(1.)
    require((vector(cr, 2) and all(map(fraction, cr))) if compton else cr is None)
    require(fraction(vr) if conversion else vr is None)
    require('compton_reject' in old and 'conversion_reject' in old)
