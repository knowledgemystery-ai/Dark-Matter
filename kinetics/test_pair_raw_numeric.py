"""Raw JSON number admission; synthetic receipts, mocked geodesic solver."""
import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import finite_cooling_pair_mixture_audit_reference as audit

CUT=[.05,.1,.2,.5,1.,2.,4.,8.,16.]
CDF=[.01,.03,.08,.2,.4,.6,.8,.9,.99]
STREAM=dict(mean_Mpc=[.2,.3],global_Jensen_upper_Mpc=.4,
            quantile_brackets_Mpc=[[.1,.2],[.1,.2],[.2,.3]])


def inputs(eos):
    ref=dict(eos_sha256=hashlib.sha256(eos.read_bytes()).hexdigest(),reference_sha256='a'*64)
    old=dict(Omega_h2=.12,CDF_at_probes=CDF.copy(),streaming=dict(mean_Mpc=[.1,.2],global_Jensen_upper_Mpc=.3))
    shape=dict(count_fraction_by_epoch=[[.5,.45,.05],[0,0,0]],
               q2_weighted_count_fraction_by_epoch=[[.125,.9,.25],[0,0,0]],
               fraction_below_thresholds=CDF.copy())
    mode=dict(new_scalar_recoil_shape=shape,new_scalar_omega=[[.03,.02],[0,0]])
    return (dict(**ref,anchor_temperature_GeV=.001,species_order=["86 eV scalar","stable fermion"],cdf_thresholds_p_over_T=CUT.copy(),cases=[dict(T_R_GeV=.01,Tmax_GeV=.01,species=[old,dict(Omega_h2=.57,CDF_at_probes=[0.]*len(CUT),streaming=dict(mean_Mpc=[.01,.02],global_Jensen_upper_Mpc=.03))])]),
            dict(**ref,recoil_shape_probe_thresholds=CUT.copy(),recoil_p_over_TF_lower_edges=[0.,1.,2.],
                 episodes=[dict(T_R_GeV=.01,Tmax_GeV=.01,modes=[dict(copy.deepcopy(mode),steps=32,incoming_momentum_bins=42,epoch_order=["pre","post"]),dict(copy.deepcopy(mode),steps=64,incoming_momentum_bins=56,epoch_order=["pre","post"])])]))


def mutations(eos):
    def old(a): return a['cases'][0]['species'][0]
    def mode(b,i=1): return b['episodes'][0]['modes'][i]
    def shape(b,i=1): return mode(b,i)['new_scalar_recoil_shape']
    def set_both(b,k,v):
        for i in (0,1): shape(b,i)['fraction_below_thresholds'][k]=v
    cases=[
        ('prompt CDF false',lambda a,b:old(a)['CDF_at_probes'].__setitem__(0,False)),
        ('prompt CDF true',lambda a,b:old(a)['CDF_at_probes'].__setitem__(-1,True)),
        ('coarse CDF false',lambda a,b:shape(b,0)['fraction_below_thresholds'].__setitem__(0,False)),
        ('fine CDF false',lambda a,b:shape(b)['fraction_below_thresholds'].__setitem__(0,False)),
        ('pair CDF true',lambda a,b:set_both(b,-1,True)),
        ('prompt CDF numeric string',lambda a,b:old(a)['CDF_at_probes'].__setitem__(0,'0.01')),
        ('pair CDF huge integer',lambda a,b:set_both(b,-1,10**400)),
        ('prompt probe true',lambda a,b:a['cdf_thresholds_p_over_T'].__setitem__(4,True)),
        ('pair probe string',lambda a,b:b['recoil_shape_probe_thresholds'].__setitem__(4,'1.0')),
        ('prompt probe string',lambda a,b:a['cdf_thresholds_p_over_T'].__setitem__(0,'0.05')),
        ('edge false',lambda a,b:b['recoil_p_over_TF_lower_edges'].__setitem__(0,False)),
        ('edge true',lambda a,b:b['recoil_p_over_TF_lower_edges'].__setitem__(1,True)),
        ('edge string',lambda a,b:b['recoil_p_over_TF_lower_edges'].__setitem__(2,'2')),
        ('count false',lambda a,b:shape(b)['count_fraction_by_epoch'][1].__setitem__(0,False)),
        ('count string',lambda a,b:shape(b)['count_fraction_by_epoch'][0].__setitem__(0,'0.5')),
        ('count huge integer',lambda a,b:shape(b)['count_fraction_by_epoch'][0].__setitem__(0,10**400)),
        ('moment false',lambda a,b:shape(b)['q2_weighted_count_fraction_by_epoch'][1].__setitem__(0,False)),
        ('moment true',lambda a,b:shape(b)['q2_weighted_count_fraction_by_epoch'][0].__setitem__(1,True)),
        ('moment string',lambda a,b:shape(b)['q2_weighted_count_fraction_by_epoch'][0].__setitem__(1,'0.9')),
        ('omega false',lambda a,b:mode(b)['new_scalar_omega'][1].__setitem__(0,False)),
        ('omega true',lambda a,b:mode(b)['new_scalar_omega'][0].__setitem__(0,True)),
        ('omega string',lambda a,b:mode(b)['new_scalar_omega'][0].__setitem__(0,'0.03')),
        ('omega unused string',lambda a,b:mode(b)['new_scalar_omega'][0].__setitem__(1,'0.02')),
        ('omega ragged',lambda a,b:mode(b)['new_scalar_omega'][1].pop()),
        ('prompt omega false',lambda a,b:old(a).__setitem__('Omega_h2',False)),
        ('prompt omega true',lambda a,b:old(a).__setitem__('Omega_h2',True)),
        ('prompt omega string',lambda a,b:old(a).__setitem__('Omega_h2','0.12')),
        ('prompt omega huge integer',lambda a,b:old(a).__setitem__('Omega_h2',10**400)),
        ('prompt omega unsupported integer dtype',lambda a,b:old(a).__setitem__('Omega_h2',10**30)),
    ]
    for label,mutate in cases:
        a,b=inputs(eos); mutate(a,b); yield label,a,b


def valid_inputs(eos):
    for prompt,pair in ((.12,.03),(.12,0.),(0,.03),(1,1)):
        a,b=inputs(eos); a['cases'][0]['species'][0]['Omega_h2']=prompt
        for mode in b['episodes'][0]['modes']: mode['new_scalar_omega'][0][0]=pair
        yield f'weights {prompt},{pair}',a,b
    a,b=inputs(eos)
    b['recoil_shape_probe_thresholds'].append(110)
    for mode,v in zip(b['episodes'][0]['modes'],(.9999999999999997,1.0000000000000004)):
        mode['new_scalar_recoil_shape']['fraction_below_thresholds'].append(v)
    yield 'archive-like CDF roundoff',a,b
    a,b=inputs(eos); b['recoil_p_over_TF_lower_edges']=[0,1,2]
    a['cases'][0]['species'][0]['CDF_at_probes']=[0,0,0,0,0,1,1,1,1]
    yield 'integer CDF and edges',a,b


class PairRawNumericTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        root=Path(tmp.name); self.eos=root/'eos'; self.eos.write_text('synthetic EOS\n')
        self.prompt=root/'p'; self.pair=root/'q'

    def run_case(self,a,b):
        self.prompt.write_text(json.dumps(a,allow_nan=False)); self.pair.write_text(json.dumps(b,allow_nan=False))
        return audit.run(self.eos,self.prompt,self.pair)

    def test_raw_types(self):
        for label,a,b in mutations(self.eos):
            with self.subTest(label=label),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as producer:
                with self.assertRaises(ValueError): self.run_case(a,b)
                producer.assert_not_called()

    def test_numeric_controls(self):
        for label,a,b in valid_inputs(self.eos):
            with self.subTest(label=label),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as producer:
                r=self.run_case(a,b)['cases'][0]
                json.dumps(r,allow_nan=False)
                old=a['cases'][0]['species'][0]['Omega_h2']; new=b['episodes'][0]['modes'][1]['new_scalar_omega'][0][0]
                self.assertEqual(r['pair_fraction_of_two_component_count'],new/(old+new))
                producer.assert_called_once()


if __name__=='__main__': unittest.main()
