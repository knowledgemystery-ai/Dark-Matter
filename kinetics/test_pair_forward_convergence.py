"""Regression of the existing producer forward-resolution gate (mocked geodesics)."""
import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import finite_cooling_pair_mixture_audit_reference as audit

CUT=[.05,.1,.2,.5,1.,2.,4.,8.,16.]
CDF=[.01,.02,.03,.04,.05,.1,.2,.5,.9]
STREAM=dict(mean_Mpc=[.3,.4],global_Jensen_upper_Mpc=.5,
            quantile_brackets_Mpc=[[.05,.2],[.2,.3],[.3,.4]])


def inputs(eos):
    ref=dict(eos_sha256=hashlib.sha256(eos.read_bytes()).hexdigest(),reference_sha256='a'*64)
    old=dict(Omega_h2=.12,CDF_at_probes=CDF.copy(),streaming=dict(mean_Mpc=[.1,.2],global_Jensen_upper_Mpc=.3))
    shape=dict(count_fraction_by_epoch=[[.5,.45,.05],[0.,0.,0.]],
               q2_weighted_count_fraction_by_epoch=[[.125,.9,.25],[0.,0.,0.]],
               fraction_below_thresholds=CDF.copy())
    mode=dict(new_scalar_recoil_shape=shape,new_scalar_omega=[[.03,.02],[0.,0.]])
    p=dict(T_R_GeV=.01,Tmax_GeV=.01,species=[old,copy.deepcopy(old)])
    q=dict(T_R_GeV=.01,Tmax_GeV=.01,max_relative_forward_change=0.,
           modes=[dict(copy.deepcopy(mode),steps=32,incoming_momentum_bins=42,epoch_order=['pre','post']),
                  dict(copy.deepcopy(mode),steps=64,incoming_momentum_bins=56,epoch_order=['pre','post'])])
    return (dict(**ref,anchor_temperature_GeV=.001,species_order=['86 eV scalar','stable fermion'],cdf_thresholds_p_over_T=CUT.copy(),cases=[p]),
            dict(**ref,recoil_shape_probe_thresholds=CUT.copy(),recoil_p_over_TF_lower_edges=[0.,1.,2.],episodes=[q]))


def mutations():
    def modes(b): return b['episodes'][0]['modes']
    yield 'coarse 3.3 percent',lambda b:modes(b)[0]['new_scalar_omega'][0].__setitem__(0,.031)
    yield 'fine x10, stale zero metadata',lambda b:modes(b)[1]['new_scalar_omega'][0].__setitem__(0,.3)
    yield 'coarse vanishes',lambda b:modes(b)[0]['new_scalar_omega'][0].__setitem__(0,0.)
    yield 'fine zero with nonzero coarse',lambda b:modes(b)[1]['new_scalar_omega'][0].__setitem__(0,0.)
    yield 'coarse threshold boundary',lambda b:modes(b)[0]['new_scalar_omega'][0].__setitem__(0,.03*1.006)
    yield 'coarse missing',lambda b:modes(b)[0].pop('new_scalar_omega')
    for label,raw in [('null',None),('empty',[]),('one row',[[.03,.02]]),
                      ('ragged',[[.03,.02],[0.]]),('negative',[[-.03,.02],[0.,0.]]),
                      ('bool',[[True,.02],[0.,0.]]),('string',[['.03',.02],[0.,0.]]),
                      ('infinity',[[float('inf'),.02],[0.,0.]]),('nan',[[float('nan'),.02],[0.,0.]])]:
        yield 'coarse '+label,lambda b,raw=raw:modes(b)[0].update(new_scalar_omega=raw)
    yield 'finite ratio overflow',lambda b:(modes(b)[0]['new_scalar_omega'][0].__setitem__(0,1e308),modes(b)[1]['new_scalar_omega'][0].__setitem__(0,1e-308))
    def epoch_cancellation(b):
        for m,raw in zip(modes(b),([[.031,.02],[.029,0.]],[[.03,.02],[.03,0.]])):
            m['new_scalar_omega']=raw
    yield 'equal total but opposite epoch errors',epoch_cancellation


def valid_controls():
    yield 'equal',[[.03,.02],[0.,0.]],[[.03,.02],[0.,0.]]
    yield 'within threshold',[[.0301,.02],[0.,0.]],[[.03,.02],[0.,0.]]
    yield 'near threshold below',[[.03*1.00599,.02],[0.,0.]],[[.03,.02],[0.,0.]]
    yield 'zero-weight endpoint',[[0.,.02],[0.,0.]],[[0.,.02],[0.,0.]]
    yield 'archived abundance 1',[[0,0],[3.0272568417584734e-10,9.45870859299902e-10]],[[0,0],[3.0214642929195713e-10,9.457341440929429e-10]]
    yield 'archived abundance 2',[[3.570745181342536e-10,2.0212047844601788e-9],[1.532598461605198e-10,3.047605682479741e-10]],[[3.565016892961816e-10,2.021038109468129e-9],[1.5293822608128558e-10,3.047558573493791e-10]]
    yield 'producer masks zero fine epoch',[[.0301,.02],[.01,0.]],[[.03,.02],[0.,0.]]


class ForwardConvergenceTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name); self.eos=self.root/'eos'; self.eos.write_bytes(b'fixture')

    def run_case(self,a,b):
        p=self.root/'prompt.json'; q=self.root/'pair.json'
        p.write_text(json.dumps(a)); q.write_text(json.dumps(b))
        return audit.run(self.eos,p,q)

    def test_reject_unconverged_or_malformed_coarse_vacuum(self):
        for label,mutate in mutations():
            a,b=inputs(self.eos); mutate(b)
            with self.subTest(label=label),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                with self.assertRaises(ValueError): self.run_case(a,b)
                stream.assert_not_called()

    def test_admit_existing_producer_gate_and_zero_endpoint(self):
        for label,coarse,fine in valid_controls():
            a,b=inputs(self.eos)
            for m,raw in zip(b['episodes'][0]['modes'],(coarse,fine)): m['new_scalar_omega']=raw
            with self.subTest(label=label),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
                row=self.run_case(a,b)['cases'][0]
                json.dumps(row,allow_nan=False)
                n=sum(x[0] for x in fine)
                self.assertEqual(row['conditional_mixture_scalar_Omega_h2'],.12+n)
                self.assertEqual(row['pair_fraction_of_two_component_count'],n/(.12+n))
                self.assertEqual(row['pair_shape_absolute_max_CDF_probe_difference'],0.)
                stream.assert_called_once()


if __name__=='__main__': unittest.main()
