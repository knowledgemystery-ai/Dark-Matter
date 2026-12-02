"""Prompt PSD clipping, support representability and publication regressions."""
import json
import tempfile
import unittest
import warnings
from pathlib import Path
from unittest.mock import patch

import numpy as np
import export_finite_cooling_class_psd_reference as export

N='count_fraction_per_epoch_species_bin'
P='p_over_T_squared_fractional_number_moment_per_epoch_species_bin'
K='Omega_h2_per_GeV_times_yield'


class Background:
    gs0=1.
    T0=export.TF
    def __init__(self,eos): pass
    def scale(self,t): return 1.


def fixture(eos,source,counts,p2,omega):
    width=len(counts)
    norm=[1./width]*width
    def case(tmax):
        final=tmax==.05
        return {'Tmax_GeV':tmax,'T_R_GeV':.01,
                'species':[{'Omega_h2':.1},{'Omega_h2':omega if final else .1}],
                N:[[norm,counts if final else norm],[[0.]*width]*2],
                P:[[norm,p2 if final else norm],[[0.]*width]*2]}
    source.write_text(json.dumps({'eos_sha256':export.checksum(eos),
        'anchor_temperature_GeV':export.TF,'species_order':['86 eV scalar','stable fermion'],
        'cases':[case(.01),case(.05)]},allow_nan=False))


def snapshot(path):
    return (path.exists(),{p.name:p.read_bytes() for p in path.iterdir()} if path.exists() else {})


class PromptSupport(unittest.TestCase):
    def test_last_component_rejected_before_its_smoothing_and_any_publication(self):
        adverse={
            'clipped_overflow':([1e307,1e307,1e-16],[8.8e307,8.8e307,1e307],.1),
            'zero_weight':([1.1e-15,1e307],[1.1e-15,1e307],1e-5),
            'nonfinite_expected_m2':([.5,.5],[1e100,1e100],1e207),
            'normalized_overflow':([.5,.5,1e-16],[8.8e307,8.8e307,1e307],.1),
            'clipped_above_limit':([.4,.6,1e-16],[.4,.6,1e-8],.1),
        }
        for name,(counts,p2,omega) in adverse.items():
            for existing in (False,True):
                for policy in ('always','error'):
                    with self.subTest(name=name,existing=existing,policy=policy), tempfile.TemporaryDirectory() as tmp:
                        root=Path(tmp); eos=root/'eos'; eos.write_text('synthetic EOS\n'); source=root/'receipt'; out=root/'out'
                        fixture(eos,source,counts,p2,omega)
                        if existing:
                            out.mkdir(); (out/'instant-scalar-sigma0.10.dat').write_bytes(b'previous'); (out/'unrelated').write_bytes(b'keep')
                        before=snapshot(out)
                        with patch.object(export,'Background',side_effect=Background), patch.object(export,'conversion',return_value={K:2*np.pi**2/45}), patch.object(export,'smooth',wraps=export.smooth) as smooth, warnings.catch_warnings():
                            warnings.simplefilter(policy,RuntimeWarning)
                            with self.assertRaises(ValueError):
                                export.write(eos,source,out,5200)
                            self.assertEqual(smooth.call_count,6)
                        self.assertEqual(snapshot(out),before)

    def test_valid_clipped_support_and_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); eos=root/'eos'; eos.write_text('synthetic EOS\n'); source=root/'receipt'; out=root/'out'
            counts=[.4,.6,1e-16]; p2=[.4,2.4,1e-13]
            fixture(eos,source,counts,p2,.1)
            with patch.object(export,'Background',side_effect=Background), patch.object(export,'conversion',return_value={K:2*np.pi**2/45}):
                receipt=export.write(eos,source,out,5200)
            json.dumps(receipt,allow_nan=False)
            self.assertEqual(len(receipt['components']),8)
            for record in receipt['components']:
                self.assertEqual(record['sha256'],export.checksum(out/record['file']))
                self.assertLess(max(abs(x) for x in record['relative_table_trapezoid_defects']),1e-7)
            self.assertEqual(receipt['components'][-1]['clipped_number_fraction'],1e-16)


if __name__=='__main__':
    unittest.main()
