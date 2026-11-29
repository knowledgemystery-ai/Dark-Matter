from pathlib import Path
import hashlib
import sys

old=Path('gate_original.py').read_text()
assert hashlib.sha256(old.encode()).hexdigest()=='b722381885b6872d624afe32436dff95d76299cc7a1c01872ad228c80068c641'
start='    at_least_two_neval=len(neval_values)>=2\n'
addition='''    grid_sample_pairs={(int(r["grid_n"]),int(r["vegas_neval"])) for r in checks}
    samples_by_grid={g:{n for gg,n in grid_sample_pairs if gg==g} for g in grid_values}
    complete_2x2=any(len(samples_by_grid[g]&samples_by_grid[h])>=2
                     for i,g in enumerate(grid_values) for h in grid_values[i+1:])
'''
patched=old.replace(start,start+addition).replace('at_least_two_neval) and len(checks)>=4','at_least_two_neval) and len(checks)>=4 and complete_2x2').replace('       "multiple_monte_carlo_sample_counts":at_least_two_neval,\n','       "multiple_monte_carlo_sample_counts":at_least_two_neval,\n       "distinct_grid_neval_pairs":len(grid_sample_pairs),\n       "complete_2x2_grid_neval_coverage":complete_2x2,\n')
assert old!=patched
Path('gate_patched.py').write_text(patched)
print('original_sha256',hashlib.sha256(old.encode()).hexdigest())
print('patched_sha256',hashlib.sha256(patched.encode()).hexdigest())

def make(n,v,success=True,mass=.1):
    return dict(grid_n=n,vegas_neval=v,single_record_passes_preliminary_criteria=success,mass_over_T=mass,rest_width=1.,parent_dof=4,qmin=1e-4,qmax=30.)

def load(s):
    # Isolate the exact aggregation stage; no BEST solver or per-record rate tests are implied.
    ns={'inspect_record':lambda r,*args:r}
    exec(compile(s,'pinned_gate.py','exec'),ns)
    return ns['evaluate_records']

cases=[('diagonal duplicates',[(28,3000),(28,3000),(56,12000),(56,12000)],False),('four distinct but no rectangle',[(28,3000),(28,12000),(56,3000),(84,12000)],False),('historical settings full rectangle',[(28,3000),(28,12000),(56,3000),(56,12000)],True),('complete rectangle with duplicate and extra',[(28,3000),(28,12000),(56,3000),(56,12000),(28,3000),(84,24000)],True),('empty',[],False),('three settings',[(28,3000),(28,12000),(56,3000)],False)]
orig,fix=load(old),load(patched)
for name,pairs,expected in cases:
    records=[make(*p) for p in pairs]
    a,b=orig(records),fix(records)
    print(name, 'old=',a['source_agreement_verified'],'new=',b['source_agreement_verified'],'expected=',expected,'pairs=',b.get('distinct_grid_neval_pairs'))
    assert b['source_agreement_verified']==expected
    assert not b['freezeout_or_CLASS_validated']
    if name in ('diagonal duplicates','four distinct but no rectangle'):
        assert a['source_agreement_verified']
records=[make(28,3000),make(28,12000),make(56,3000),make(56,12000,False)]
assert not orig(records)['source_agreement_verified'] and not fix(records)['source_agreement_verified']
records[-1]=make(56,12000,mass=.2)
assert not orig(records)['source_agreement_verified'] and not fix(records)['source_agreement_verified']
print('PASS: 8 targeted aggregation cases, 2 old false positives reproduced. Synthetic validated-check fixtures only.')
