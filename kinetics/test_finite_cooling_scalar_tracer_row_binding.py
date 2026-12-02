"""Native exporter row consistency, not PSD authenticity or CLASS validation."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import prepare_finite_cooling_scalar_tracer_reference as target


def exercise(root,pairmix,fault,existing):
    psd,out=root/'psd',root/'out'
    psd.mkdir()
    rows=[]
    for i,(key,sigma) in enumerate((('instant',.10),('instant',.14),('ratio5',.10),('ratio5',.14))):
        name=f'{key}-scalar{"-pair-mix" if pairmix else ""}-sigma{sigma:.2f}.dat'
        np.savetxt(psd/name,np.array([[.1,.5],[.3,.2],[1.,.01]])*(i+1))
        row=dict(case=key,sigma_ln_q=sigma,species='scalar',file=name,
                 sha256=hashlib.sha256((psd/name).read_bytes()).hexdigest(),
                 actual_fixed_count_Omega_h2=(i//2+1)*1e-10)
        if pairmix: row.update(prompt_omega_h2=0.,first_order_pair_omega_h2=row['actual_fixed_count_Omega_h2'])
        else: row['mass_eV']=86
        rows.append(row)
    source=dict(components=rows,q_from_p_over_T=.7)
    if pairmix: source.update(prompt_sha256='a'*64,pairs_sha256='b'*64)
    if fault=='swap_history': rows[-1].update(file=rows[1]['file'],sha256=rows[1]['sha256'])
    elif fault=='swap_width': rows[-1].update(file=rows[2]['file'],sha256=rows[2]['sha256'])
    elif fault=='alias': rows[-1]['file']='./'+rows[-1]['file']
    elif fault=='wrong_width_count':
        rows[-1]['actual_fixed_count_Omega_h2']*=.5
        if pairmix: rows[-1]['first_order_pair_omega_h2']*=.5
    elif fault=='bad_component': rows[-1]['prompt_omega_h2']=1e-10
    elif fault=='missing_component': del rows[-1]['first_order_pair_omega_h2']
    elif fault=='bad_mass': rows[-1]['mass_eV']=87
    elif fault=='missing_mass': del rows[-1]['mass_eV']
    elif fault=='bad_q': source['q_from_p_over_T']=0.
    elif fault=='legacy':
        del source['q_from_p_over_T']
        for i,row in enumerate(rows):
            name=f'input{i}.dat'; (psd/name).write_bytes((psd/row['file']).read_bytes()); row['file']=name
    elif fault=='subset': source['components']=rows[1:2]
    manifest=root/'manifest.json'; manifest.write_text(json.dumps(source))
    if existing:
        out.mkdir(); (out/'sentinel').write_bytes(b'preserve')
    before=out.exists(),{p.name:p.read_bytes() for p in out.iterdir()} if out.exists() else {}
    gate=dict(scale=1.,maximum_residual=5e-7)
    with patch.object(target,'scan',return_value=dict(best=gate,at_native_scale_1=gate)) as scan:
        value=None; error=None
        try: value=target.prepare(psd,manifest,out)
        except ValueError as exc: error=str(exc)
        after=out.exists(),{p.name:p.read_bytes() for p in out.iterdir()} if out.exists() else {}
        return value,error,scan.call_count,before,after


class NativeRowBindingTests(unittest.TestCase):
    def test_native_metadata_failures_preflight(self):
        for pairmix in (False,True):
            bad=('swap_history','swap_width','alias','wrong_width_count','bad_q')+(
                ('bad_component','missing_component') if pairmix else ('bad_mass','missing_mass'))
            for existing in (False,True):
                for fault in bad:
                    with self.subTest(pairmix=pairmix,existing=existing,fault=fault), tempfile.TemporaryDirectory() as d:
                        value,error,calls,before,after=exercise(Path(d),pairmix,fault,existing)
                        self.assertIsNone(value)
                        self.assertIsNotNone(error)
                        self.assertEqual(calls,0)
                        self.assertEqual(before,after)

    def test_native_and_legacy_subsets(self):
        for pairmix in (False,True):
            for existing in (False,True):
                for fault,n in (('native',4),('legacy',4),('subset',1)):
                    with self.subTest(pairmix=pairmix,existing=existing,fault=fault), tempfile.TemporaryDirectory() as d:
                        value,error,calls,before,after=exercise(Path(d),pairmix,fault,existing)
                        self.assertIsNone(error)
                        self.assertEqual(len(value['cases']),n)
                        self.assertEqual(calls,n)
                        for row in value['cases']:
                            self.assertEqual(row['remap_sha256'],hashlib.sha256(after[1][row['name']+'.dat']).hexdigest())
                        if existing: self.assertEqual(after[1]['sentinel'],b'preserve')


if __name__=='__main__':
    unittest.main()
