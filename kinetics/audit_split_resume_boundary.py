"""Execute actual split preflight/resume/writer slices with manufactured states, not a solver."""
import copy
import hashlib
import json
import sys
import tempfile
from pathlib import Path
from textwrap import dedent
from types import SimpleNamespace

import numpy as np
from early_pole_split_checkpoint_integrity import seal, validate_records


def signature(s):
    h = 2166136261
    for c in s.encode():
        h = ((h ^ c) * 16777619) & 0xffffffff
    return [len(s.encode()), f'{h:08x}']


def state_digest(x):
    return hashlib.sha256(np.asarray(x, dtype='<f8').tobytes()).hexdigest()


def slices(s):
    p = '    if type(count) is not int' if '    if type(count) is not int' in s else '    if checkpoint_every<1'
    pre = s[s.index(p):s.index('    if strength<0.')]
    a = s.index('    if resume:\n        old=json.loads')
    b = s.index('    def store(k):', a)
    c = s.index('    for j in range(start,limit):', b)
    return pre, s[a:b], s[b:c]


def main(path, candidate):
    pre, resume, writer = slices(Path(path).read_text())
    rows = []
    def test(name, expected, mutate=None, *, reseal=False, order='slow-elastic-slow',
             weighted=False, inactive=False, **overrides):
        count, duration, start = 8, 2e-7, 2
        weights = (1,2,3,1,2,3,1,2) if weighted else None
        unit = duration / (sum(weights) if weighted else count)
        boundaries = np.r_[0, np.cumsum(weights)]*unit if weighted else None
        if weighted:
            boundaries[-1] = duration
        z0 = np.array([.2,.1,.3,.4,0.,0.])
        z = np.array([.2,.1,.3,.45,0.,0.])
        # Two hard cells; two scalar bins; two ledger entries.
        z0 = np.r_[z0, 0., 0.]
        z = np.r_[z, 0., 0.]
        # Set scalar state at positions 4,5 (hard_cells=2).
        z0[4:6] = [.1,.2]; z[4:6] = [.15,.2]
        physics = {'format': 2 if candidate else 1, 'count': count}
        def part(h):
            return dict(h=h, rho_drift=2e-14, entropy_gain=1e-12, history=[.1,1e-14],
                        count_drift=[0.,0.], entropy_lower_bound=1e-12)
        controls=[]
        for j in range(start):
            h=unit if not weighted else weights[j]*unit
            q=part(h)
            if order=='elastic-slow-elastic': q['elastic_substeps']=[part(h/2),part(h/2)]
            controls.append(q)
        update=dict(mode='full',fractional_mD2_change=.1,max_response_change_over_initial_mD2=.2,
                    response_phases=[0.]*8,response_delta_over_initial_mD2=[[.1,.2]]*8,
                    soft_packet_mean_ratio=1.,soft_packet_ratio_quantiles=[1.]*5)
        def picture(k):
            return dict(step=k,exposure=duration*k/count if not weighted else float(boundaries[k]),
                        cold_bins=[.1,.2],instantaneous_source_by_q=[.1,.2],
                        charged_and_photon_counts=[1.,2.,3.],hard_logits=[[1.,2.],[3.,4.]],
                        hard_moments=[[.1,.2],[.3,.4]])
        active = not inactive and order=='slow-elastic-slow'
        p=dict(physics=physics,steps_done=start,state=z.tolist(),state_digest=state_digest(z),
               states=[float(z0[4:6].sum()),.32,float(z[4:6].sum())],
               controls=[] if inactive else controls,pictures=[] if inactive else [picture(k) for k in (0,1,2)],
               updates=[copy.deepcopy(update) for _ in range(start)] if active else [],
               slow_calls=start if order=='elastic-slow-elastic' else 2*start,
               compton_reject=None if inactive else [.1,.2], conversion_reject=None if inactive else .1)
        if candidate: p=seal(p)
        if mutate is not None: mutate(p)
        if candidate and reseal: p=seal(p)
        with tempfile.TemporaryDirectory() as d:
            ck=Path(d)/'p.json'
            ck.write_text(json.dumps(p))
            env=dict(np=np,json=json,Path=Path,checkpoint=ck,resume=True,physics=physics,z0=z0,
                     state_digest=state_digest,count=count,duration=duration,weights=weights,boundaries=boundaries,
                     strength=0. if inactive else 1.,same_soft_strength=0.,active=object() if active else None,
                     M=SimpleNamespace(ns=z0[4:6],j0=4,n=2,M=SimpleNamespace(r=[0,1,2])),
                     photon_scattering=None if inactive else SimpleNamespace(),
                     conversion=None if inactive else SimpleNamespace(),snapshots=not inactive,
                     screening_update='full' if active else 'frozen',outer_order=order,
                     stop_after=None,checkpoint_every=1,progress_every=0,validate_records=validate_records,seal=seal,
                     atomic_write=lambda path,value: Path(path).write_text(json.dumps(value,allow_nan=False)))
            env.update(overrides)
            try:
                exec(compile(dedent(pre),'<preflight>','exec'),env)
                exec(compile(dedent(resume),'<resume>','exec'),env)
                exec(compile(dedent(writer),'<writer>','exec'),env)
                env['store'](env['start'])
                written=json.loads(ck.read_text())
                # Writer must preserve all restored diagnostics, including valid equal stop.
                for k in ('states','controls','pictures','updates','slow_calls','compton_reject','conversion_reject'):
                    assert written[k]==p[k], k
                if candidate: assert written==p
                accepted=True
            except (ValueError,TypeError,KeyError,AttributeError,OverflowError,AssertionError):
                accepted=False
        rows.append(dict(name=name,expected=expected,accepted=accepted,match=expected==accepted))
    test('valid',True)
    test('equal_stop',True,stop_after=2)
    test('later_stop',True,stop_after=3)
    test('earlier_stop',False,stop_after=1)
    test('weighted',True,weighted=True)
    test('alternate_one_advance',True,order='elastic-slow-elastic')
    test('inactive',True,inactive=True)
    test('weighted_alternate',True,weighted=True,order='elastic-slow-elastic')
    test('fractional_stop',False,stop_after=2.5)
    test('boolean_stop',False,stop_after=True)
    test('fractional_checkpoint_interval',False,checkpoint_every=1.5)
    test('boolean_progress_interval',False,progress_every=False)
    test('nan_duration',False,duration=float('nan'))
    test('fractional_count',False,count=8.5)
    def mut(key,value): return lambda p:p.__setitem__(key,value)
    test('wrong_physics',False,mut('physics',{}))
    test('changed_interior_history',False,lambda p:p['states'].__setitem__(1,999.))
    test('changed_control',False,lambda p:p['controls'][0].__setitem__('rho_drift',0.))
    test('changed_response',False,lambda p:p['updates'][0].__setitem__('fractional_mD2_change',.3))
    test('changed_snapshot',False,lambda p:p['pictures'][1]['cold_bins'].__setitem__(0,.3))
    test('changed_calls',False,mut('slow_calls',9))
    test('changed_rejection',False,mut('conversion_reject',.5))
    test('bad_endpoint',False,lambda p:p['states'].__setitem__(-1,.4),reseal=True)
    test('bad_state_digest',False,lambda p:p['state'].__setitem__(0,.5),reseal=True)
    test('short_controls',False,lambda p:p['controls'].pop(),reseal=True)
    test('negative_calls',False,mut('slow_calls',-1),reseal=True)
    test('bool_calls',False,mut('slow_calls',False),reseal=True)
    test('low_default_calls',False,mut('slow_calls',2),reseal=True)
    test('low_alternate_calls',False,mut('slow_calls',1),reseal=True,order='elastic-slow-elastic')
    test('missing_pictures',False,mut('pictures',[]),reseal=True)
    test('duplicate_snapshot',False,lambda p:p['pictures'][2].__setitem__('step',1),reseal=True)
    test('wrong_exposure',False,lambda p:p['pictures'][2].__setitem__('exposure',.1),reseal=True,weighted=True)
    test('bad_picture_shape',False,lambda p:p['pictures'][1].__setitem__('hard_moments',[[.1,.2]]),reseal=True)
    test('bool_history',False,lambda p:p['states'].__setitem__(1,True),reseal=True)
    test('nan_history',False,lambda p:p['states'].__setitem__(1,float('nan')))
    test('negative_compton',False,mut('compton_reject',[-1.,.2]),reseal=True)
    test('wrong_compton_shape',False,mut('compton_reject',[.1]),reseal=True)
    test('negative_conversion',False,mut('conversion_reject',-.1),reseal=True)
    test('huge_conversion',False,mut('conversion_reject',1.1),reseal=True)
    test('inactive_nonnull',False,mut('compton_reject',[0.,0.]),reseal=True,inactive=True)
    test('inactive_missing_key',False,lambda p:p.pop('conversion_reject'),reseal=True,inactive=True)
    test('wrong_response_mode',False,lambda p:p['updates'][0].__setitem__('mode','debye'),reseal=True)
    test('wrong_control_h',False,lambda p:p['controls'][0].__setitem__('h',.1),reseal=True)
    test('wrong_half_step_h',False,lambda p:p['controls'][0]['elastic_substeps'][0].__setitem__('h',.1),reseal=True,order='elastic-slow-elastic')
    test('boolean_control_gain',False,lambda p:p['controls'][0].__setitem__('entropy_gain',True),reseal=True)
    test('resealed_plausible_history_not_authentication',True,lambda p:p['states'].__setitem__(1,.31),reseal=True)
    test('resealed_fraction_rounding',True,mut('conversion_reject',float(np.nextafter(1.,2.))),reseal=True)
    print(json.dumps(dict(candidate=candidate,signatures=[signature(x) for x in (pre,resume,writer)],
                          passed=sum(r['match'] for r in rows),total=len(rows),rows=rows),indent=2))
    if candidate and not all(r['match'] for r in rows): raise SystemExit(1)

if __name__=='__main__': main(sys.argv[1],sys.argv[2]=='candidate')
