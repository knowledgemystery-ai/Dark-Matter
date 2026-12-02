"""Pair mixture B/U normalization, actual q^2 and node admission regressions."""
import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import export_finite_cooling_pair_mixture_reference as export

K='Omega_h2_per_GeV_times_yield'
BASE=dict(gs0=3.91,T0=.001,scale=1.,conv=1.,nodes=5200)


class Index:
    def __index__(self):
        return 5200


def fixture(eos,pa,pb):
    a=dict(eos_sha256=export.sha(eos),reference_sha256='a'*64,
           anchor_temperature_GeV=export.TF,species_order=['86 eV scalar','stable fermion'],cases=[])
    b=dict(eos_sha256=export.sha(eos),reference_sha256='a'*64,episodes=[])
    for tmax,tr in ((.01,.01),(.05,.01)):
        p=dict(Tmax_GeV=tmax,T_R_GeV=tr,species=[dict(Omega_h2=2.**-30),dict(Omega_h2=.12)],
            count_fraction_per_epoch_species_bin=[[[.25,.25],[.25,.25]],[[.25,.25],[.25,.25]]],
            p_over_T_squared_fractional_number_moment_per_epoch_species_bin=[[[.25,.5625],[.25,.5625]],[[.25,.5625],[.25,.5625]]])
        modes=[]
        for steps,bins in ((32,42),(64,56)):
            modes.append(dict(steps=steps,incoming_momentum_bins=bins,epoch_order=['pre','post'],
                new_scalar_omega=[[2.**-32,0.],[2.**-32,0.]],first_order_mixture_scalar_rms_p_over_TF=math.sqrt(1.625),
                new_scalar_recoil_shape=dict(count_fraction_by_epoch=[[.25,.25],[.25,.25]],
                    q2_weighted_count_fraction_by_epoch=[[.25,.5625],[.25,.5625]])))
        a['cases'].append(p); b['episodes'].append(dict(Tmax_GeV=tmax,T_R_GeV=tr,modes=modes))
    pa.write_text(json.dumps(a,allow_nan=False)); pb.write_text(json.dumps(b,allow_nan=False))


def snapshot(out):
    return out.exists(),{p.name:p.read_bytes() for p in out.iterdir()} if out.exists() else {}


def mocks(vals):
    class Background:
        def __init__(self,eos):
            self.gs0=vals['gs0']; self.T0=vals['T0']
        def scale(self,T):
            return vals['scale']
    return patch.object(export,'Background',side_effect=Background),patch.object(export,'conversion',return_value=vals.get('conversion',{K:vals['conv']}))


def adverse():
    cases={
        'negative_scale':{'scale':-1.},'negative_T0':{'T0':-.001},
        'double_negative_q':{'scale':-1.,'T0':-.001},'double_negative_norm':{'gs0':-3.91,'conv':-1.},
        'negative_gs0':{'gs0':-3.91},'negative_conv':{'conv':-1.},
        'string_scale':{'scale':'1.0'},'bool_scale':{'scale':True},'bool_gs0':{'gs0':True},
        'bool_conv':{'conv':True},'bool_T0':{'T0':True},'zero_dim_scale':{'scale':np.array(1.)},
        'zero_dim_gs0':{'gs0':np.array(3.91)},'zero_dim_conv':{'conv':np.array(1.)},'zero_dim_T0':{'T0':np.array(.001)},
        'missing_conversion':{'conversion':{}},'nondict_conversion':{'conversion':None},
        'q_square_overflow':{'scale':1e160},'q_square_underflow':{'scale':1e-170},
        'norm_overflow':{'gs0':1e308,'conv':1e-308},'norm_underflow':{'gs0':1e-320,'conv':1e308},
        'mass_conversion_underflow':{'conv':5e-324},'q_overflow':{'scale':1e308,'T0':1e-308},
        'q_underflow':{'scale':1e-308,'T0':1e308},'nodes_bool':{'nodes':True},'nodes_npbool':{'nodes':np.bool_(True)},
        'nodes_one':{'nodes':1},'nodes_zero':{'nodes':0},'nodes_neg':{'nodes':-5},
        'nodes_float':{'nodes':5200.},'nodes_string':{'nodes':'5200'},
    }
    for field in ('gs0','T0','scale','conv'):
        for label,value in [('zero',0.),('nan',float('nan')),('inf',float('inf'))]:
            cases[f'{field}_{label}']={field:value}
    return cases


class PairNormalization(unittest.TestCase):
    def test_bad_domain_refused_before_smoothing_and_publication(self):
        for name,changes in adverse().items():
            for existing in (False,True):
                with self.subTest(name=name,existing=existing),tempfile.TemporaryDirectory() as tmp:
                    p=Path(tmp); eos,pa,pb,out=[p/k for k in ('eos','prompt','pairs','out')]
                    eos.write_text('synthetic EOS\n'); fixture(eos,pa,pb)
                    if existing:
                        out.mkdir(); (out/'instant-scalar-pair-mix-sigma0.10.dat').write_bytes(b'previous')
                    before=snapshot(out); vals=BASE|changes; b,c=mocks(vals)
                    with b as background,c,patch.object(export,'smooth') as smooth:
                        with self.assertRaises(ValueError):
                            export.run(eos,pa,pb,out,vals['nodes'])
                        smooth.assert_not_called()
                        if name.startswith('nodes_'):
                            background.assert_not_called()
                    self.assertEqual(snapshot(out),before)

    def test_valid_scalar_types_and_integer_index_protocol(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); eos,pa,pb,out=[p/k for k in ('eos','prompt','pairs','out')]
            eos.write_text('synthetic EOS\n'); fixture(eos,pa,pb)
            baseline=None
            for changes in ({},{'gs0':np.float64(3.91),'T0':np.float64(.001),'scale':np.float64(1.),
                'conv':np.float64(1.),'nodes':np.int64(5200)},{'nodes':Index()},{'nodes':np.array(5200)}):
                vals=BASE|changes; b,c=mocks(vals)
                with b,c:
                    receipt=export.run(eos,pa,pb,out,vals['nodes'])
                json.dumps(receipt,allow_nan=False)
                observed=receipt,snapshot(out)
                if baseline is None: baseline=observed
                else: self.assertEqual(observed,baseline)

    def test_positive_native_eos(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); eos,pa,pb,out=[p/k for k in ('eos','prompt','pairs','out')]
            np.savetxt(eos,[[0.,3.91,3.36],[1e-5,3.91,3.36],[.001,10.75,10.75],[.01,10.75,10.75]])
            fixture(eos,pa,pb)
            receipt=export.run(eos,pa,pb,out,5200)
            self.assertGreater(receipt['q_from_p_over_T'],0.)
            self.assertEqual(len(receipt['components']),4)
            json.dumps(receipt,allow_nan=False)
            for row in receipt['components']:
                self.assertEqual(row['sha256'],export.sha(out/row['file']))


if __name__=='__main__':
    unittest.main()
