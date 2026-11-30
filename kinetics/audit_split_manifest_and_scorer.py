"""Isolated split source manifest/scorer prefix checks; synthetic files, no trajectory."""
import hashlib
import json
import os
import re
import sys
import tempfile
from pathlib import Path
from textwrap import dedent

import numpy as np
from early_pole_split_checkpoint_integrity import seal, verify_payload
from audit_split_resume_boundary import signature, state_digest


def main(producer, scorer):
    producer, scorer = Path(producer).read_text(), Path(scorer).read_text()
    marker='    if checkpoint:\n        physics.update'
    fragment=producer[producer.index(marker):producer.index('    start=0',producer.index(marker))] if '    start=0' in producer else producer
    prefix=scorer[scorer.index("    p=d['physics']"):scorer.index('    model=Cold(')] if '    model=Cold(' in scorer else scorer
    assert signature(fragment)==[2174,'369f1be9'] and signature(prefix)==[533,'b04caef3']
    checks={}
    with tempfile.TemporaryDirectory() as tmp:
        cwd=Path.cwd()
        root=Path(tmp)
        try:
            os.chdir(root)
            code=root/'producer.py'
            code.write_bytes(b'producer')
            for name in re.findall("'(early_pole_[a-z_]+)'",fragment):
                (root/(name+'.py')).write_bytes(name.encode())
            files=root/'results';files.mkdir()
            witness=root/'witness';witness.mkdir()
            fine='early-pole-spectrum-fine-m06-2026-11-26.json.gz'
            third='early-pole-spectrum-third-m06-2026-11-26.json.gz'
            (files/fine).write_bytes(b'fine raw')
            (files/third).write_bytes(b'third raw')
            profile=witness/'profiles.json';profile.write_bytes(b'profiles')
            (witness/fine).write_bytes(b'witness raw')
            def get(aperture=None,mix=0.):
                env=dict(checkpoint=True,physics={},np=np,scipy_version='test',state_digest=state_digest,
                         z0=[1.],hashlib=hashlib,Path=Path,__file__=str(code),grid='fine',
                         aperture_grid=aperture,witness_mix=mix,PROFILES=profile)
                exec(compile(dedent(fragment),'<manifest>','exec'),env)
                return env['physics']
            a=get();b=get('third',.5)
            checks['format2']=a['format']==2
            checks['unchanged']=a==get()
            checks['one_grid']=list(a['archive_inputs'])==[fine]
            checks['both_grids_and_witness']=set(b['archive_inputs'])=={fine,third,'witness_profile','witness_spectrum'}
            checks['actual_bytes']=a['archive_inputs'][fine]==hashlib.sha256(b'fine raw').hexdigest()
            checks['manifest_code_count']=len(a['graph_code'])==15
            dep=root/'early_pole_screened_elastic_channel_sum_reference.py'
            dep.write_bytes(b'changed dependency')
            checks['elastic_channels_changed']=a['graph_code']!=get()['graph_code']
            dep.write_bytes(b'early_pole_screened_elastic_channel_sum_reference')
            (files/third).write_bytes(b'changed third')
            checks['aperture_only']=a==get() and b['archive_inputs']!=get('third',.5)['archive_inputs']
            profile.write_bytes(b'changed profile')
            checks['witness_profile_changed']=b['archive_inputs']['witness_profile']!=get('third',.5)['archive_inputs']['witness_profile']
            (witness/fine).write_bytes(b'changed witness spectrum')
            checks['witness_spectrum_changed']=b['archive_inputs']['witness_spectrum']!=get('third',.5)['archive_inputs']['witness_spectrum']
            (files/fine).write_bytes(b'changed fine')
            checks['primary_grid_changed']=a['archive_inputs']!=get()['archive_inputs']
            (files/fine).unlink()
            try: get()
            except FileNotFoundError: checks['missing_file_fails_closed']=True
            else: checks['missing_file_fails_closed']=False
        finally: os.chdir(cwd)
    def score_prefix(d):
        try:
            exec(compile(dedent(prefix),'<score prefix>','exec'),dict(d=d,verify_payload=verify_payload))
            return True
        except (ValueError,TypeError,KeyError,AttributeError): return False
    def payload(fmt): return dict(physics=dict(format=fmt,count=2),steps_done=2,controls=[{'rho_drift':1e-15}])
    old=payload(1);new=seal(payload(2));changed=dict(new,controls=[{'rho_drift':0.}])
    checks.update(legacy_complete=score_prefix(old),new_complete=score_prefix(new),
                  changed_new_rejected=not score_prefix(changed),unsealed_new_rejected=not score_prefix(payload(2)),
                  unknown_rejected=not score_prefix(payload(3)),bool_format_rejected=not score_prefix(payload(True)),
                  fractional_format_rejected=not score_prefix(payload(2.0)),
                  incomplete_rejected=not score_prefix(seal(dict(payload(2),steps_done=1))),
                  resealed_not_authentication=score_prefix(seal(changed)))
    print(json.dumps(dict(signatures=[signature(fragment),signature(prefix)],passed=sum(checks.values()),
                          total=len(checks),checks=checks),indent=2))
    assert all(checks.values())

if __name__=='__main__': main(*sys.argv[1:3])
