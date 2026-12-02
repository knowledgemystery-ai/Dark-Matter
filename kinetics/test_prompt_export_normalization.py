"""Prompt PSD normalization-domain and node admission regressions."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import export_finite_cooling_class_psd_reference as export

N='count_fraction_per_epoch_species_bin'
P='p_over_T_squared_fractional_number_moment_per_epoch_species_bin'
K='Omega_h2_per_GeV_times_yield'
BASE=dict(gs0=3.91,T0=.001,scale=1.,conv=1.,nodes=5200)


class Index:
    def __index__(self):
        return 5200


def fixture(eos,source):
    def case(tmax,tr):
        return {'Tmax_GeV':tmax,'T_R_GeV':tr,
                'species':[{'Omega_h2':1e-9},{'Omega_h2':.12}],
                N:[[[.25,.25],[.25,.25]],[[.25,.25],[.25,.25]]],
                P:[[[.25,.36],[.3025,.4225]],[[.25,.36],[.3025,.4225]]]}
    source.write_text(json.dumps({'eos_sha256':export.checksum(eos),
        'anchor_temperature_GeV':export.TF,'species_order':['86 eV scalar','stable fermion'],
        'cases':[case(.01,.01),case(.05,.01)]},allow_nan=False))


def snapshot(path):
    return (path.exists(),{p.name:p.read_bytes() for p in path.iterdir()} if path.exists() else {})


def mocks(vals):
    class Background:
        def __init__(self,eos):
            self.gs0=vals['gs0']; self.T0=vals['T0']
        def scale(self,T):
            return vals['scale']
    return (patch.object(export,'Background',side_effect=Background),
            patch.object(export,'conversion',return_value=vals.get('conversion',{K:vals['conv']})))


class PromptNormalization(unittest.TestCase):
    def test_bad_domain_refused_before_smoothing_and_publication(self):
        adverse={
            'negative_scale':{'scale':-1.},'negative_T0':{'T0':-.001},
            'double_negative_q':{'scale':-1.,'T0':-.001},'double_negative_norm':{'gs0':-3.91,'conv':-1.},
            'negative_gs0':{'gs0':-3.91},'negative_conv':{'conv':-1.},
            'string_scale':{'scale':'1.0'},'bool_scale':{'scale':True},'bool_gs0':{'gs0':True},
            'bool_conv':{'conv':True},'bool_T0':{'T0':True},'zero_dim_scale':{'scale':np.array(1.)},
            'zero_dim_gs0':{'gs0':np.array(3.91)},'zero_dim_conv':{'conv':np.array(1.)},
            'zero_dim_T0':{'T0':np.array(.001)},'missing_conversion':{'conversion':{}},
            'nondict_conversion':{'conversion':None},'q_square_overflow':{'scale':1e160},
            'q_square_underflow':{'scale':1e-170},'norm_overflow':{'gs0':1e308,'conv':1e-308},
            'norm_underflow':{'gs0':1e-308,'conv':1e308},'q_overflow':{'scale':1e308,'T0':1e-308},
            'q_underflow':{'scale':1e-308,'T0':1e308},'nodes_bool':{'nodes':True},
            'nodes_npbool':{'nodes':np.bool_(True)},'nodes_one':{'nodes':1},'nodes_zero':{'nodes':0},
            'nodes_neg':{'nodes':-5},'nodes_float':{'nodes':5200.},'nodes_string':{'nodes':'5200'},
        }
        for field in ('gs0','T0','scale','conv'):
            for label,value in [('zero',0.),('nan',float('nan')),('inf',float('inf'))]:
                adverse[f'{field}_{label}']={field:value}
        for name,changes in adverse.items():
            for existing in (False,True):
                with self.subTest(name=name,existing=existing), tempfile.TemporaryDirectory() as temp:
                    p=Path(temp); eos=p/'eos'; eos.write_text('synthetic EOS\n'); source=p/'source'; out=p/'out'
                    fixture(eos,source)
                    if existing:
                        out.mkdir(); (out/'instant-scalar-sigma0.10.dat').write_bytes(b'previous')
                    before=snapshot(out); vals=BASE|changes
                    b,c=mocks(vals)
                    with b as background,c,patch.object(export,'smooth') as smooth:
                        with self.assertRaises(ValueError):
                            export.write(eos,source,out,vals['nodes'])
                        smooth.assert_not_called()
                        if name.startswith('nodes_'):
                            background.assert_not_called()
                    self.assertEqual(snapshot(out),before)

    def test_valid_scalar_types_and_integer_index_protocol(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp); eos=p/'eos'; eos.write_text('synthetic EOS\n'); source=p/'source'; out=p/'out'
            fixture(eos,source)
            baseline=None
            for changes in ({},{'gs0':np.float64(3.91),'T0':np.float64(.001),'scale':np.float64(1.),
                'conv':np.float64(1.),'nodes':np.int64(5200)},{'nodes':Index()},{'nodes':np.array(5200)}):
                vals=BASE|changes; b,c=mocks(vals)
                with b,c:
                    receipt=export.write(eos,source,out,vals['nodes'])
                json.dumps(receipt,allow_nan=False)
                observed=(receipt,snapshot(out))
                if baseline is None:
                    baseline=observed
                else:
                    self.assertEqual(observed,baseline)

    def test_positive_native_eos(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp); eos=p/'eos'; source=p/'source'; out=p/'out'
            np.savetxt(eos,[[0.,3.91,3.36],[1e-5,3.91,3.36],[.001,10.75,10.75],[.01,10.75,10.75]])
            fixture(eos,source)
            receipt=export.write(eos,source,out,5200)
            self.assertGreater(receipt['q_from_p_over_T'],0.)
            self.assertEqual(len(receipt['components']),8)
            json.dumps(receipt,allow_nan=False)
            for record in receipt['components']:
                self.assertEqual(record['sha256'],export.checksum(out/record['file']))


if __name__=='__main__':
    unittest.main()
